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

structure = './molecules/n_acenes/dodecacene.xyz'
basis = 'STO-3G'
active_space = range(139,189)
sym = 'D2h'
spin_sq = 0
charge = 0
n_froz = 139
distributed = True
layers = 1

n_jobs = os.environ.get("SLURM_NTASKS")
print("SLURM_NTASKS",n_jobs)
name = os.path.basename(structure).replace(".xyz","")

name_basis_path = os.path.join(name,basis)

if os.path.exists(name) is False:
    os.mkdir(name)
if os.path.exists(name_basis_path) is False:
    os.mkdir(name_basis_path)

name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
if os.path.exists(name_basis_layer_path) is False:
    os.mkdir(name_basis_layer_path)

print(distributed, layers)
if distributed:
    pattern = 'alltoall'
    counts = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_energy_5000spb_10maxiter_5batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_SCI_5000spb_10maxiter_5batches")
else:
    pattern = 'heavyhex'
    counts = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_energy_5000spb_10maxiter_5batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_SCI_5000spb_10maxiter_5batches")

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
                layers=1,
                device='real',
                shots=10_000, 
                optimization_level=3, 
                channel='ibm_quantum_platform',
                instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
                distributed=distributed, 
                backend_name='ibm_quebec', 
                samples_per_batch=5000,
                max_iterations=10,
                num_batches=5,
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                verbose=True)

print(name, basis, distributed, layers)
if os.path.exists(counts) is True:
    out, general_name = initlucj(runjobs=False, postprocess=True, bitarraypath=counts)
    finalE = initlucj.nuclear_repulsion_energy + out[-1][-1].energy
    subspace_dimension = out[-1][-1].sci_state.ci_strs_a.size * out[-1][-1].sci_state.ci_strs_b.size
    out[-1][-1].sci_state.save(save_SCI)
    with open(save_energy, 'w') as f:
        for i in name, basis, distributed, layers,subspace_dimension, finalE:
            f.writelines(f"{i}\n")
else:
    print("No counts!")
