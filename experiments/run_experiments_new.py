#!/usr/bin/env python
# coding: utf-8

# In[ ]:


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


# In[ ]:


data  = ['structure','basis','sym','spin_sq','charge','n_froz','active_space']


# In[ ]:


n_acene_params = pd.read_excel("nacenes_parameters.xlsx",index_col=0)[data]
diatomic_params = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)[data]
h2n_params  = pd.read_excel("h2n_parameters.xlsx",index_col=0)[data]


# In[ ]:


# parameters =  {
#     'iterations' : 10,   # Number of SQD iterations
#     'batches' : 5,      # Number of batches
#     'samples' : 20000,  # Number of samples per batch
#     'davidson' : 200    # Maximum number of Davidson Cycles
# }


# In[ ]:


for _, row in diatomic_params.iterrows():
    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    name = os.path.basename(structure).replace(".xyz","")
    
    name_basis_path = os.path.join(name,basis)
    
    
    if os.path.exists(name) is False:
        os.mkdir(name)
    if os.path.exists(name_basis_path) is False:
        os.mkdir(name_basis_path)

    
    
    for distributed, layers in product([False,True],range(1,5,2)):
        name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
        if os.path.exists(name_basis_layer_path) is False:
            os.mkdir(name_basis_layer_path)
        print(distributed, layers)
        if distributed:
            pattern = 'alltoall'
            counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
            FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
        else:
            pattern = 'heavyhex'
            counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
            FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
            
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
                        shots = 10_000, 
                        optimization_level = 3, 
                        channel='ibm_quantum_platform',
                        instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
                        distributed=distributed, 
                        backend_name='ibm_quebec', 
                        samples_per_batch = 5000,
                        max_iterations=10,
                        num_batches=5,
                        save_molden=False,
                        verbose=False)
    
        
        if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
            general_name = initlucj(runjobs=True,postprocess=False)
            for i in glob(f"*{general_name}*"):
                move(i,name_basis_layer_path)
        else:
            print(f"{counts} exists, you can preprocess now.")


# In[ ]:




