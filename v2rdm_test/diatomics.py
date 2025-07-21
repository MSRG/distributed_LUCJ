#!/usr/bin/env python
# coding: utf-8

# In[1]:


import pandas as pd
import seaborn as sns
import matplotlib as plt
import numpy as np
from glob import glob
import psi4
import os
import sys
import psutil
from mendeleev.fetch import fetch_table

import ast

pwd = os.getcwd()
path2top = pwd.replace(os.path.expanduser('~')+'/','')
rel = len(path2top.split('/'))*"../"
sys.path.insert(0, rel)

import hilbert
import numpy as np
import pandas as pd
import re



# In[19]:


availablememory = np.floor(psutil.virtual_memory().available / (1024.0 ** 3)).astype(int)
threads_count = psutil.cpu_count()


# In[21]:


threads_count


# In[3]:


basis_sets = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']


# In[4]:


ptable = fetch_table("elements").set_index("symbol")['electronic_configuration']
configs = {'H':{'1s':1, '2s':0, '2p':0},
'Li':{'1s':2, '2s':1, '2p':"E"},
'Be':{'1s':2, '2s':2, '2p':"E"},
'B':{'1s':2, '2s':2, '2p':1},
'C':{'1s':2, '2s':2, '2p':2},
'N':{'1s':2, '2s':2, '2p':3},
'O':{'1s':2, '2s':2, '2p':4},
'F':{'1s':2, '2s':2, '2p':5}}


# In[5]:


configsdf = pd.DataFrame(configs).T


# In[6]:


def genCAS(configurations):
    
    if configurations['1s']==1:
        Ncore = [0, 0, 0, 0]
        Nactorb = [1, 0, 0, 0]
    else:
        Ncore = [1, 0, 0, 0]
        Nactorb = [2, 0, 1, 1]
        
    return np.array(Ncore), np.array(Nactorb)


# In[7]:


def readxyz(path):
    with open(path,'r') as f:
        xyz = f.read()
        xyz = "symmetry c2v\n"+'\n'.join(xyz.replace("\n ",'\n').split('\n')[1:-1])
    return xyz


# In[8]:


def write_input_initialize(inputname, molname, xyz, inactive,active, basis_set='sto-3g',n_threads=16,memory=8):
    topstring=f"""
set_num_threads({n_threads})
set_memory("{memory} GB")
molecule {molname} {{
{xyz}
}}

set {{
  basis {basis_set}
  scf_type df
  reference ROHF
  restricted_docc {inactive}
  active {active}
  
}}

scf_e, scf_wfn = energy('hf',return_wfn=True)
print(f"{molname},{basis_set},SCF Energy,{{scf_e}}")

casscf_e = energy('casscf',ref_wfn=scf_wfn)
print(f"{molname},{basis_set},CASSCF Energy,{{casscf_e}}")

clean_options()

set {{
  basis {basis_set}
  scf_type df
  reference ROHF
  fci TRUE
  restricted_docc [0, 0, 0, 0]
  active {str(list(np.array(ast.literal_eval(inactive))+np.array(ast.literal_eval(active))))}
}}

activate({molname})
fci_e = energy('fci',ref_wfn=scf_wfn)


print(f"{molname},{basis_set},FCI Energy,{{fci_e}}")

"""

    with open(inputname, 'w') as f:
        f.write(topstring)
        


# In[9]:


def write_v2rdm(inputname, molname, xyz, inactive, active, pc, pathtohilbert, basis_set='sto-3g',n_threads=16,memory=8,orbopt_frequency=500,r_convergence=1e-5,e_convergence=1e-4,orbopt_gradient_convergence=1e-4,orbopt_energy_convergence=1e-8):
    with open(inputname, 'w') as f:
        f.write(f"""sys.path.insert(0, "{pathtohilbert}")
import hilbert
set_num_threads({n_threads})
set_memory("{memory} GB")
molecule {molname} {{
{xyz}
}}


set {{
  basis {basis_set}
  scf_type df
  reference ROHF
  restricted_docc {inactive}
  active {active}
  
}}

set hilbert {{
  positivity {pc}
  r_convergence {r_convergence}
  e_convergence {e_convergence}
  orbopt_gradient_convergence {orbopt_gradient_convergence}
  orbopt_energy_convergence {orbopt_energy_convergence}
  orbopt_frequency {orbopt_frequency}
}}

activate({molname})

v2rdm_e = energy('v2rdm-casscf')
print(f"{molname},{basis_set},v2rdm({pc}) Energy,{{v2rdm_e}}")
""")


# In[10]:


def genrun(path,name,time="1-00:00:00",cores=16,memory='500'):
    runfile=f"""#!/bin/bash
#SBATCH -t {time}
#SBATCH -J {name}
#SBATCH -N 1
#SBATCH --cpus-per-task={cores}
#SBATCH --mem-per-cpu={memory}
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --error={name}.e%J
#SBATCH --output={name}.o%J

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

module load apptainer

echo "Starting on $(hostname) with $OMP_NUM_THREADS threads"
apptainer exec -C -B $(pwd) /home/gjones/projects/def-jacobsen/gjones/psi4qiskitnature.sif /opt/miniconda/bin/psi4 -i $(pwd)/{name}_input.dat -o $(pwd)/{name}_output.dat > $(pwd)/{name}.out 2>&1
echo "Finished"
"""
    with open(os.path.join(path,f'{name}_run.sh'),'w') as g:
        g.write(runfile)


# In[11]:


topdir = 'diatomics'


# In[12]:


df = pd.read_excel('updated_diatomics_parameters.xlsx',index_col=0)
df['structure'] = [os.path.basename(i).replace('.xyz','') for i in df['structure']] 
df['active_space'] = [len(range(*map(int,i.replace('range(','').replace(')','').split(',')))) for i in df['active_space']]


# In[13]:


df


# In[14]:


def find_hilbert(path):
    path2top = path.replace(os.path.expanduser('~')+'/','')
    rel = len(path2top.split('/'))*"../"
    return rel


# In[ ]:





# In[ ]:





# In[15]:


elements = []
for i in sorted(glob("../../molecules/diatomics/*xyz")):
    # Get the diatomic name and split on capital letter
    name = os.path.basename(i).replace('.xyz','')
    count_active = int(df[(df['structure'] == name)&(df['basis']=='STO-3G')]['active_space'])
    count_core = int(df[(df['structure'] == name)&(df['basis']=='STO-3G')]['n_froz'])

    A, B = re.findall('[A-Z][^A-Z]*', name)
    elements.append(A)
    elements.append(B)
    

    # print(A,Aconf)
    if count_active==2:
        totalcore = "[0, 0, 0, 0]"
        totalactorb = f"[{count_active}, 0, 0, 0]"
    elif count_active==5:
        totalcore = f"[{count_core}, 0, 0, 0]"
        totalactorb = f"[3, 0, 1, 1]"
    else:
        totalcore = f"[{count_core}, 0, 0, 0]"
        totalactorb = f"[4, 0, 2, 2]"
        
    # grab the xyz
    xyz = readxyz(i)
    

    for basis in basis_sets:
        basis_path = os.path.join(topdir,basis)
        struct_path = os.path.join(basis_path,name)
        if os.path.exists(basis_path)==False:
            os.mkdir(basis_path)
        if os.path.exists(struct_path)==False:
            os.mkdir(struct_path)      

        
        hilbert_path = find_hilbert(os.path.join(os.getcwd(),struct_path))

        write_input_initialize(os.path.join(struct_path,f"{name}_input.dat"), name, xyz, totalcore,totalactorb, basis_set=basis,n_threads=threads_count, memory=availablememory)
        genrun(struct_path,name)
        write_v2rdm(os.path.join(struct_path,f"{name}_DQG_input.dat"), name, xyz, totalcore, totalactorb, "DQG", hilbert_path, basis_set=basis,n_threads=threads_count, memory=availablememory)
        genrun(struct_path,f"{name}_DQG")


# In[ ]:





# In[ ]:




