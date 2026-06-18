#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import sys
sys.path.append("../") # go to parent dir

import pandas as pd
import numpy as np
import os, json
from shutil import move
import seaborn as sns
import matplotlib.pyplot as plt
from dlucj.generallucj import LUCJ
from itertools import product
from qiskit import qpy
from glob import glob
from tqdm import tqdm


# In[ ]:


data  = ['structure','basis','sym','spin_sq','charge','n_froz','active_space']


# In[ ]:


n_acene_params = pd.read_excel("nacenes_parameters.xlsx",index_col=0)[data]
diatomic_params = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)[data]
h2n_params  = pd.read_excel("h2n_parameters.xlsx",index_col=0)[data]
h2n_params = h2n_params[h2n_params['basis']!='cc-pVQZ']
h2n_params['2n'] = [int(os.path.basename(i).strip("H.xyz")) for i in h2n_params['structure']]


# # These are the dataframes with the structures we want to rerun

# In[ ]:


n_acene_params[(n_acene_params.structure.str.contains("dodeca|undeca"))&(n_acene_params['basis']=='STO-3G')]


# In[ ]:


#h2n_params[(h2n_params['2n']>18)&(h2n_params['2n']<42)]
h2n_params[(h2n_params['2n']==26) & (h2n_params['basis']=='STO-3G')]


# Example on how to run the old H2 example:

# In[ ]:


# n_shots = 10_000_000
n_shots = 80_000
# n_shots = None
if n_shots == 10_000_000 or 80_000:
    shot_ext = f"{n_shots}_"
else:
    shot_ext = ""

samples_per_batch = 5_000
max_iterations= 10
num_batches= 5


# In[ ]:


rerunacene = n_acene_params[(n_acene_params.structure.str.contains("dodeca|undeca"))&(n_acene_params['basis']=='STO-3G')]
rerunh2n = h2n_params[(h2n_params['2n']>=26)]
rerundf = pd.concat([rerunh2n,rerunacene])


# In[ ]:





# In[ ]:


postprocessed = []
out = []
for _, row in rerundf.iterrows():
    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    name = os.path.basename(structure).replace(".xyz","")
    layers = 1
    device = 'real'
    backend_name = 'ibm_quebec'

    name_basis_path = os.path.join(name, basis)
    name_basis_layer_path = os.path.join(name_basis_path, f"L{layers}")

    for distributed, layers in product([False,True],[1]):
        if distributed:
            pattern = 'alltoall'
            counts = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz")
            FCIDUMP = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP")
            save_energy = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_energy_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches.txt")
            save_SCI = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_SCI_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches")
        else:
            pattern = 'heavyhex'
            counts = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz")
            FCIDUMP = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP")
            save_energy = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_energy_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches.txt")
            save_SCI = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_SCI_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches")

        initlucj = LUCJ(structure, 
                        basis,
                        sym, 
                        n_froz = n_froz, 
                        active_space=active_space, 
                        n_electrons = None, 
                        n_orbitals=None, 
                        spin_sq = spin_sq, 
                        charge=charge, 
                        pattern = pattern, 
                        layers = layers,
                        device = 'real',
                        shots = n_shots, 
                        optimization_level = 3, 
                        channel='ibm_quantum_platform',
                        instance="",
                        distributed=distributed, 
                        backend_name='ibm_quebec', 
                        samples_per_batch = samples_per_batch,
                        max_iterations=max_iterations,
                        num_batches=num_batches,
                        # carryover_threshold=1e-6,
                        max_cycle=200,
                        save_molden=False,
                        n_jobs=1,
                        verbose=True)


        if os.path.exists(counts) is True: # and os.path.exists(save_energy) is False:
            print(name, basis, distributed, layers)
            print(os.path.exists(counts) is True and os.path.exists(save_energy) is False)
            finalE, subspace = initlucj(runjobs=False,postprocess=True,bitarraypath=counts,usefulqrum=True)
            with open(save_energy,'w') as f:
                for i in name, basis, distributed, layers, subspace, finalE:
                   f.writelines(f"{i}\n")
        else:
            print(f"{counts} does not exist yet... run it")




# In[ ]:




