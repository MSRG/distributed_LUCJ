#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import pandas as pd
import re
from glob import glob
import psi4
import os
import sys
import psutil
import matplotlib as plt


# In[2]:


availablememory = np.floor((psutil.virtual_memory().available / (1024.0 ** 3))* 0.75).astype(int) 
# availablememory = 16

threads_count = psutil.cpu_count()


# In[ ]:





# In[3]:


print(f"Number of threads: {threads_count}")
print(f"Available memory (Gb): {availablememory}")


# In[4]:


basis_sets = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']


# In[5]:


def run(basis_set, xyz_str, core_space, active_space, memory=availablememory, threads=threads_count):
    """
    Run HF, CASSCF, FCI
    
    parameters
    ----------
    basis_set: str
        Basis set for the calculations
    
    xyz_str: str
        xyz coordinates as a string for Psi4     
    
    core_space: list
        List of orbitals, denote this is symmetry dependent
        
    active_space: list
        List of orbitals, denote this is symmetry dependent
        
    memory: int
        Available memory on device

    threads: int
        Number of threads/cores for parallelization

    returns
    -------
    energies: dict
        Dictionary containing converged energies
        
    """
    psi4.core.set_num_threads(threads)   
    psi4.set_memory(f"{memory}GB")
    psi4.core.be_quiet()
    geom = psi4.geometry(xyz_str)
    psi4.set_options({'reference': 'ROHF',
                      'scf_type':'df',
                      'basis':basis_set,
                      'restricted_docc':core_space,
                      'active':active_space
                     })
    
    
    scf_e, scf_wfn = psi4.energy('hf',return_wfn=True)
    print(f"SCF Energy, {scf_e:.8f}")
    casscf_e = psi4.energy('casscf',ref_wfn=scf_wfn)
    print(f"CASSCF Energy,{casscf_e:.8f}")
    
    psi4.core.clean_options()
    
    psi4.set_options({'reference': 'ROHF',
                      'scf_type':'df',
                      'basis':basis,
                      'fci':True,
                      'restricted_docc':[0, 0, 0, 0],
                      'active':list(scf_wfn.nmopi())
                     })
    print(list(scf_wfn.nmopi()))
    psi4.activate(geom)

    fci_e = psi4.energy('fci',ref_wfn=scf_wfn)
    
    
    print(f"FCI Energy,{fci_e:.8f}")
    
    print(totalcore)
    print(totalactorb)
    print(list(scf_wfn.nmopi()))

    print()    
    psi4.core.clean_options()
    psi4.core.clean()
    psi4.core.clean_timers()
    psi4.core.clean_variables()    

    energies = {'HF': scf_e, 'CASSCF':casscf_e, 'FCI':fci_e}
    return energies


# In[6]:


df = pd.read_excel('updated_diatomics_parameters.xlsx',index_col=0)
df['structure'] = [os.path.basename(i).replace('.xyz','') for i in df['structure']] 
df['active_space'] = [len(range(*map(int,i.replace('range(','').replace(')','').split(',')))) for i in df['active_space']]


# In[7]:


def readxyz(path):
    with open(path,'r') as f:
        xyz = f.read()
        xyz = "symmetry c2v\n"+'\n'.join(xyz.replace("\n ",'\n').split('\n')[1:-1])
    return xyz


# In[ ]:


hydrogen_chains = {}
for i in sorted(glob("./hydrogen_chains/*xyz"),key=lambda x: int(x.split('/')[-1].split('.')[0].strip('H'))):
    print(i)
    name = os.path.basename(i).replace('.xyz','')
    # Get the diatomic name and split on capital letter
    n_electron = int(i.split('/')[-1].split('.')[0].strip('H'))
    print(f"H{n_electron}")


    
    
    totalcore = "[ 0, 0, 0, 0]"
    totalactorb = f"[ {n_electron}, 0, 0, 0]"
    
    # grab the xyz
    xyz = readxyz(i)
    
    hydrogen_chains[name]={}
    for basis in basis_sets:
        out = run(basis, xyz, totalcore, totalactorb, memory=availablememory, threads=threads_count)
        hydrogen_chains[name][basis]=out


# In[ ]:


diatomics = {}
for i in sorted(glob("./diatomics/*xyz")):
    print(i)
    # Get the diatomic name and split on capital letter
    name = os.path.basename(i).replace('.xyz','')
    count_active = int(df[(df['structure'] == name) & (df['basis'] == 'STO-3G')]['active_space'].iloc[0])
    count_core = int(df[(df['structure'] == name) & (df['basis'] == 'STO-3G')]['n_froz'].iloc[0])


    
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
    
    diatomics[name]={}
    for basis in basis_sets:
        out = run(basis, xyz, totalcore, totalactorb, memory=availablememory, threads=threads_count)
        diatomics[name][basis]=out


# In[ ]:


diatomics


# In[ ]:




