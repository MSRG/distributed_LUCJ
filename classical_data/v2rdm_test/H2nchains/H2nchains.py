#!/usr/bin/env python
# coding: utf-8

# In[1]:


#! cc-pvdz structure (6,6) active space Test DQG
import psi4
import os
import sys
sys.path.insert(0, '../../..')
import hilbert
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm

import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)


# In[2]:


# positivity_conditions = ["D","DQ","DG","DQG","DQGT1","DQGT2","DQGT1T2","3POS"]
positivity_conditions = ["DQG"]


# In[3]:


def write_input_initialize(inputname, molname, xyz, n_electron, basis_set='sto-3g'):
    with open(inputname, 'w') as f:
        f.write(f"""
set_num_threads(12)
molecule {molname} {{
0 1
{xyz}
}}

set {{
  basis {basis_set}
  scf_type pk
  maxiter 500
  d_convergence      1e-10  
  restricted_docc [ 0, 0, 0, 0, 0, 0, 0, 0 ]
  active [ {n_electron // 2}, 0, 0, 0, 0, {n_electron // 2}, 0, 0 ]
  
}}
scfe,scfwfn = energy('hf',return_wfn=True)
energy('fci',ref_wfn=scfwfn)
""")


# In[4]:


def write_input(inputname, molname, xyz, n_electron, pc, basis_set='sto-3g'):
    with open(inputname, 'w') as f:
        f.write(f"""sys.path.insert(0, '../../../..')
import hilbert
set_num_threads(12)
molecule {molname} {{
0 1
{xyz}
}}

set {{
  basis {basis_set}
  scf_type pk
  maxiter 500
  d_convergence      1e-10  
  restricted_docc [ 0, 0, 0, 0, 0, 0, 0, 0 ]
  active [ {n_electron // 2}, 0, 0, 0, 0, {n_electron // 2}, 0, 0 ]
  
}}

scfe,scfwfn = energy('hf',return_wfn=True)
set hilbert {{
  positivity {pc}
  # convergence in the primal/dual errors
  r_convergence  1e-5
  # Convergence in the primal/dual gap
  e_convergence  1e-6  
}}

activate({molname})

energy('v2rdm-casscf',ref_wfn=scfwfn)
""")


# In[ ]:





# In[5]:


# In[6]:


# chains=np.arange(2,22,2)
chains=np.arange(2,18,2)
radius_range=np.linspace(0.6,3,100)
print(min(chains),max(chains))


# In[7]:


chain_dict = {}
for i in tqdm(chains):
    dirname = f"H{i}"
    if os.path.exists(dirname)==False:
        os.mkdir(dirname)
    
    xyz = ''.join([f'H {0:>8f} {0:>8f} {j*0.74:>8f}\n' for j in range(i)])
    write_input_initialize(os.path.join(dirname,f"H{i}_input.dat"),f"H{i}",xyz,i)
    for pc in positivity_conditions:
        print(i,pc)
        write_input(os.path.join(dirname,f"H{i}_{pc}_input.dat"),f"H{i}",xyz,i,pc)


# In[8]:


chain_dict


# In[ ]:




