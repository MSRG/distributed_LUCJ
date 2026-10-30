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

n_shots = 1000000
if n_shots is not None:
    shot_ext = f"{n_shots}_"
else:
    shot_ext = ""

structure = './molecules/n_acenes/undecacene.xyz'
basis = 'STO-3G'
active_space = range(128, 174)
sym = 'D2h'
spin_sq = 0
charge = 0
n_froz = 128
distributed = False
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
    counts = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_dLUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_dLUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_dLUCJ_energy_20000spb_10maxiter_25batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_dLUCJ_SCI_20000spb_10maxiter_25batches")
else:
    pattern = 'heavyhex'
    counts = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_LUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_LUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_LUCJ_energy_20000spb_10maxiter_25batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{shot_ext}{name}_{basis}_L{layers}_real_ibm_pittsburgh_LUCJ_SCI_20000spb_10maxiter_25batches")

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
                shots=n_shots, 
                optimization_level=3, 
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed, 
                backend_name='ibm_pittsburgh', 
                samples_per_batch=20000,
                max_iterations=10,
                num_batches=25,
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                verbose=True)

if os.environ.get("RANDOM_CONTROL") == "1":
    from qiskit_addon_sqd.counts import generate_counts_bipartite_hamming, counts_to_arrays
    random_counts = counts.replace("_counts.npz", "_RANDOM_counts.npz")
    if not os.path.exists(random_counts):
        n_qubits = 2 * len(active_space)
        cd = generate_counts_bipartite_hamming(
            n_shots, n_qubits,
            hamming_right=initlucj.num_elec_a, hamming_left=initlucj.num_elec_b,
            rand_seed=int(os.environ.get("RANDOM_CONTROL_SEED", 0)),
        )
        bm, pa = counts_to_arrays(cd)
        np.savez(random_counts, bitstring_matrix_full=bm, probs_arr_full=pa)
    counts = random_counts
    save_energy = save_energy.replace("_energy_", "_RANDOM_energy_")
    save_SCI = save_SCI.replace("_SCI_", "_RANDOM_SCI_")

print(name, basis, distributed, layers)
if os.path.exists(counts) is True:
    finalE, subspace_dimension = initlucj(runjobs=False,postprocess=True,bitarraypath=counts,usefulqrum=True)
    with open(save_energy, 'w') as f:
        for i in name, basis, distributed, layers,subspace_dimension, finalE:
            f.writelines(f"{i}\n")
else:
    raise FileNotFoundError(f"Missing counts file: {counts}")