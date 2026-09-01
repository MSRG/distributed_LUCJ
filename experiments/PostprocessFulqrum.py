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
n_shots = 10_000
# n_shots = None
if n_shots == 10_000 or 80_000:
    shot_ext = f"{n_shots}_"
else:
    shot_ext = ""

# samples_per_batch = 20000
# max_iterations= 5
# num_batches= 15
samples_per_batch = 10000
max_iterations= 10
num_batches= 15


# In[ ]:


rerunacene = n_acene_params[(n_acene_params.structure.str.contains("dodeca|undeca"))&(n_acene_params['basis']=='STO-3G')]
rerunh2n = h2n_params[(h2n_params['2n']!=14)&(h2n_params['2n']!=16)]
rerundf = pd.concat([rerunh2n,rerunacene])


# In[ ]:


postprocessed = []
out = []
orig_cwd = os.getcwd()

for _, row in diatomic_params.iterrows():
    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    name = os.path.basename(structure).replace(".xyz", "")
    name_basis_path = os.path.join(name, basis)

    print(os.path.basename(structure).replace('.xyz','').strip())

    if not os.path.exists(name):
        os.mkdir(name)
    if not os.path.exists(name_basis_path):
        os.mkdir(name_basis_path)
    backend_map = {
        True: 'ibm_aachen',
        False: 'ibm_quebec',
    }   
    for distributed, layers in product([True, False], [1,3]):
        backend_name = backend_map[distributed]
        name_basis_layer_path = os.path.abspath(os.path.join(name_basis_path, f"L{layers}"))
        if not os.path.exists(name_basis_layer_path):
            os.mkdir(name_basis_layer_path)
        print(distributed, layers, backend_name)
        suffix = "dLUCJ" if distributed else "LUCJ"
        pattern = 'alltoall' if distributed else 'heavyhex'

        base_fname = f"{n_shots:05d}_{name}_{basis}_L{layers}_real_{backend_name}_{suffix}"
        noprefix_base_fname = f"{name}_{basis}_L{layers}_real_{backend_name}_{suffix}"

        counts_fname = f"{base_fname}_counts.npz"
        counts_fname_noprefix = f"{noprefix_base_fname}_counts.npz"
        FCIDUMP_fname = f"{base_fname}_FCIDUMP"
        energy_fname = (
            f"{base_fname}_energy_{samples_per_batch}spb_"
            f"{max_iterations}maxiter_{num_batches}batches.txt"
        )

        FCIDUMP = os.path.join(name_basis_layer_path, FCIDUMP_fname)
        save_energy = os.path.join(name_basis_layer_path, energy_fname)

        # Search both with and without the shot-count prefix, in the target
        # dir and in cwd, to catch files written before the prefix existed.
        search_patterns = [
            os.path.join(name_basis_layer_path, counts_fname),
            os.path.join(name_basis_layer_path, counts_fname_noprefix),
            os.path.join(orig_cwd, counts_fname),
            os.path.join(orig_cwd, counts_fname_noprefix),
        ]
        existing_files = []
        for sp in search_patterns:
            existing_files.extend(os.path.abspath(f) for f in glob(sp))

        if not existing_files:
            print(f"No existing counts file found matching '{counts_fname}' "
                  f"or '{counts_fname_noprefix}'... running")
            counts = os.path.join(name_basis_layer_path, counts_fname)
        else:
            print(f"Found existing counts file(s): {existing_files} — skipping job submission")
            counts = existing_files[0]  # already absolute

        initlucj = LUCJ(structure,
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
                        channel='ibm_quantum_platform',
                        instance="",
                        distributed=distributed,
                        backend_name=backend_name,
                        samples_per_batch=samples_per_batch,
                        max_iterations=max_iterations,
                        num_batches=num_batches,
                        max_cycle=200,
                        save_molden=False,
                        # n_jobs=16,
                        n_jobs=1,
                        verbose=True)

        # LUCJ() appears to chdir internally — restore cwd so downstream
        # relative-path logic (and the next loop iteration) isn't affected.
        os.chdir(orig_cwd)

        # if not existing_files:
        #     initlucj(runjobs=True, postprocess=False)

        # if os.path.exists(counts) and not os.path.exists(save_energy):
        if os.path.exists(counts):
            print(name, basis, distributed, layers)
            data, subspace = initlucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=False)
            subspace = data[-1][-1].sci_state.ci_strs_a.size * data[-1][-1].sci_state.ci_strs_b.size
            finalE = data[-1][-1].energy + initlucj.nuclear_repulsion_energy
            # finalE, subspace = initlucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=True)
            with open(save_energy, 'w') as f:
                for i in (name, basis, distributed, layers, subspace, finalE):
                    f.writelines(f"{i}\n")
        else:
            print(f"{counts} does not exist yet... run it")


# In[ ]:


postprocessed = []
out = []
orig_cwd = os.getcwd()

for _, row in rerunh2n.iterrows():
    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    h2n = int(rowdict['2n'])
    name = os.path.basename(structure).replace(".xyz", "")
    name_basis_path = os.path.join(name, basis)

    print(os.path.basename(structure).replace('.xyz','').strip())

    if not os.path.exists(name):
        os.mkdir(name)
    if not os.path.exists(name_basis_path):
        os.mkdir(name_basis_path)
    if h2n<26:
        backend_map = {
            True: 'ibm_pittsburgh',
            False: 'ibm_pittsburgh',
        }
    else:
        backend_map = {
            True: 'ibm_pittsburgh',
            False: 'ibm_quebec',
        }        
    for distributed, layers in product([True, False], [1]):
        backend_name = backend_map[distributed]
        name_basis_layer_path = os.path.abspath(os.path.join(name_basis_path, f"L{layers}"))
        if not os.path.exists(name_basis_layer_path):
            os.mkdir(name_basis_layer_path)
        print(distributed, layers, backend_name)
        suffix = "dLUCJ" if distributed else "LUCJ"
        pattern = 'alltoall' if distributed else 'heavyhex'

        base_fname = f"{n_shots:05d}_{name}_{basis}_L{layers}_real_{backend_name}_{suffix}"
        noprefix_base_fname = f"{name}_{basis}_L{layers}_real_{backend_name}_{suffix}"

        counts_fname = f"{base_fname}_counts.npz"
        counts_fname_noprefix = f"{noprefix_base_fname}_counts.npz"
        FCIDUMP_fname = f"{base_fname}_FCIDUMP"
        energy_fname = (
            f"{base_fname}_energy_{samples_per_batch}spb_"
            f"{max_iterations}maxiter_{num_batches}batches.txt"
        )

        FCIDUMP = os.path.join(name_basis_layer_path, FCIDUMP_fname)
        save_energy = os.path.join(name_basis_layer_path, energy_fname)

        # Search both with and without the shot-count prefix, in the target
        # dir and in cwd, to catch files written before the prefix existed.
        search_patterns = [
            os.path.join(name_basis_layer_path, counts_fname),
            os.path.join(name_basis_layer_path, counts_fname_noprefix),
            os.path.join(orig_cwd, counts_fname),
            os.path.join(orig_cwd, counts_fname_noprefix),
        ]
        existing_files = []
        for sp in search_patterns:
            existing_files.extend(os.path.abspath(f) for f in glob(sp))

        if not existing_files:
            print(f"No existing counts file found matching '{counts_fname}' "
                  f"or '{counts_fname_noprefix}'... running")
            counts = os.path.join(name_basis_layer_path, counts_fname)
        else:
            print(f"Found existing counts file(s): {existing_files} — skipping job submission")
            counts = existing_files[0]  # already absolute

        initlucj = LUCJ(structure,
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
                        channel='ibm_quantum_platform',
                        instance="",
                        distributed=distributed,
                        backend_name=backend_name,
                        samples_per_batch=samples_per_batch,
                        max_iterations=max_iterations,
                        num_batches=num_batches,
                        max_cycle=200,
                        save_molden=False,
                        n_jobs=16,
                        verbose=True)

        # LUCJ() appears to chdir internally — restore cwd so downstream
        # relative-path logic (and the next loop iteration) isn't affected.
        os.chdir(orig_cwd)

        # if not existing_files:
        #     initlucj(runjobs=True, postprocess=False)

        # if os.path.exists(counts) and not os.path.exists(save_energy):
        if os.path.exists(counts):
            print(name, basis, distributed, layers)
            finalE, subspace = initlucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=True)
            with open(save_energy, 'w') as f:
                for i in (name, basis, distributed, layers, subspace, finalE):
                    f.writelines(f"{i}\n")
        else:
            print(f"{counts} does not exist yet... run it")

