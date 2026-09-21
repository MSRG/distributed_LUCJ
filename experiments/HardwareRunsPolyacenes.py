#!/usr/bin/env python
# coding: utf-8

# In[1]:


import pandas as pd
import numpy as np
import os, json,sys
from shutil import move
import seaborn as sns
import matplotlib.pyplot as plt
from dlucj.generallucj import LUCJ
from itertools import product
from qiskit import qpy
from glob import glob


# In[ ]:





# In[2]:


data  = ['structure','basis','sym','spin_sq','charge','n_froz','active_space']


# In[3]:


n_acene_params = pd.read_excel("nacenes_parameters.xlsx",index_col=0)[data]
n_acene_params['structure'] = n_acene_params['structure'].str.removeprefix('./')
diatomic_params = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)[data]
h2n_params  = pd.read_excel("h2n_parameters.xlsx",index_col=0)[data]
h2n_params = h2n_params[h2n_params['basis']!='cc-pVQZ']
h2n_params['2n'] = [int(os.path.basename(i).strip("H.xyz")) for i in h2n_params['structure']]


# In[4]:


# from qiskit_ibm_runtime import QiskitRuntimeService


# service = QiskitRuntimeService(
#     channel='ibm_quantum_platform',
#     instance=os.environ.get('IBM_QUANTUM_INSTANCE')
# )
# job = service.job('da3ktuuaa69c739ipat0')
# job_result = job.result()

# service = QiskitRuntimeService(token=os.environ["IBM_QUANTUM_TOKEN"],channel='ibm_quantum_platform',instance=os.environ.get("IBM_QUANTUM_INSTANCE"))
# jobs = service.jobs(session_id="cc2a5a7c-a49e-4b8a-926c-f272f419a134")

# from qiskit_addon_sqd.counts import counts_to_arrays, bit_array_to_arrays
# a_res = jobs[0].result()
# b_res = jobs[1].result()

# counts = []
# for a,b in zip(a_res,b_res):
#     a_count = a.data['observable_measurements'].get_counts()
#     b_count = b.data['observable_measurements'].get_counts()

#     ab_count = {bk+ak:(av+bv)//2 for (ak,av),(bk,bv) in zip(a_count.items(),b_count.items())}
#     counts.append(ab_count)

# counts_compiled = {}
# with open("80000_H26_cc-pVDZ_L1_real_ibm_quebec_dLUCJ_meta.json","r") as f:
#     coefficients = json.load(f)['coefficients']
# for i, coeff in enumerate(coefficients):
#     for key, value in counts[i].items():
#         if key in counts_compiled.keys():
#             counts_compiled[key] += coeff*value
#         else:
#             counts_compiled[key] = coeff*value

# bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts_compiled)                    

# np.savez(f'80000_H26_cc-pVDZ_L1_real_ibm_quebec_dLUCJ_counts.npz', bitstring_matrix_full=bitstring_matrix_full, probs_arr_full=probs_arr_full)


# # These are the dataframes with the structures we want to rerun

# In[5]:


# rerunacene = n_acene_params[(n_acene_params.structure.str.contains("dodeca|undeca|heni|ico"))&(n_acene_params['basis']=='STO-3G')]
rerunacene = n_acene_params[(n_acene_params.structure.str.contains("heni|ico"))&(n_acene_params['basis']=='STO-3G')]
rerunh2n = h2n_params[(h2n_params['2n']<26)]
# rerundf = pd.concat([rerunh2n,rerunacene])


# In[6]:


len(eval(rerunacene['active_space'].iloc[0]))


# In[7]:


n_shots = 80_000


# In[8]:


for _, row in rerunacene.iterrows():

    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    name = os.path.basename(structure).replace(".xyz","")

    name_basis_path = os.path.join(name, basis)

    if not os.path.exists(name):
        os.mkdir(name)
    if not os.path.exists(name_basis_path):
        os.mkdir(name_basis_path)

    backend_name = 'ibm_pittsburgh'

    # Run LUCJ(L=1)/dLUCJ(L=1)
    # for distributed, layers in product([False, True], [1]):
    for distributed, layers in product([True], [1]):
        name_basis_layer_path = os.path.join(name_basis_path, f"L{layers}")
        if not os.path.exists(name_basis_layer_path):
            os.mkdir(name_basis_layer_path)
        print(distributed, layers)

        suffix = "dLUCJ" if distributed else "LUCJ"
        pattern = 'alltoall' if distributed else 'heavyhex'

        counts = f"{n_shots:5d}_{name}_{basis}_L{layers}_real_{backend_name}_{suffix}_counts.npz"
        FCIDUMP = f"{n_shots:5d}_{name}_{basis}_L{layers}_real_{backend_name}_{suffix}_FCIDUMP"

        # Glob pattern matching any backend (e.g., ibm_quebec, ibm_boston) with the exact shot prefix
        search_pattern = os.path.join(
            name_basis_layer_path, 
            f"{n_shots:5d}_{name}_{basis}_L{layers}_real_*_{suffix}_counts.npz"
        )

        # Also check current working directory in case files haven't been moved yet
        cwd_search_pattern = f"{n_shots:5d}_{name}_{basis}_L{layers}_real_*_{suffix}_counts.npz"

        existing_files = glob(search_pattern) + glob(cwd_search_pattern)

        if not existing_files:
            print(f"No existing counts file found matching pattern '{search_pattern}'... running")

            initlucj = LUCJ(
                structure, 
                basis,
                sym, 
                n_froz=n_froz, 
                active_space=active_space, 
                n_electrons=None, 
                n_orbitals=None, 
                spin_sq=spin_sq, 
                charge=charge, 
                pattern=pattern, 
                layers=layers,
                device='real',
                shots=n_shots, 
                optimization_level=3, 
                token=os.environ["IBM_QUANTUM_TOKEN"],
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed, 
                backend_name=backend_name, 
                samples_per_batch=5000,
                max_iterations=10,
                num_batches=5,
                save_molden=False,
                verbose=True
            )

            general_name = initlucj(runjobs=True, postprocess=False)
            for i in glob(f"*{general_name}*"):
                try:
                    move(i, name_basis_layer_path)
                except Exception: 
                    print(f"{i} is in the directory already")
        else:
            print(f"Counts file already exists ({existing_files[0]}), skipping execution.")

