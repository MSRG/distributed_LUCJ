#!/usr/bin/env python
# coding: utf-8

# In[1]:


# Imports and initializes the ExperimentManager for different databases
import pandas as pd
import numpy as np
import json
from dlucj.generallucj import LUCJ
from glob import glob
from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian
import os
import seaborn as sns
import matplotlib.pyplot as plt
from itertools import product
from math import comb
from qiskit import QuantumCircuit, QuantumRegister, qpy
from qiskit.primitives import StatevectorSampler, BitArray
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.quantum_info import SparsePauliOp
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit.visualization import plot_coupling_map, plot_circuit_layout

from qiskit_aer import AerSimulator

from qiskit_addon_sqd.counts import counts_to_arrays, bit_array_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion,SCIResult,diagonalize_fermionic_hamiltonian,solve_sci_batch
from qiskit_addon_sqd.subsampling import postselect_and_subsample
from qiskit_addon_sqd.fermion import solve_sci_batch
from functools import partial


# In[ ]:





# In[2]:


def callback(results: list[SCIResult]):
    result_history.append(results)
    iteration = len(result_history)
    # if verbose:
    print(f"Iteration {iteration}")
    for i, result in enumerate(results):
        print(f"\tSubsample {i}")
        print(f"\t\tEnergy: {result.energy + initlucj.nuclear_repulsion_energy}")
        print(f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}")


# In[3]:


data  = ['structure','basis','sym','spin_sq','charge','n_froz','active_space']
diatomic_params = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)
refDF = pd.read_excel("../classical_data/diatomics/energies.xlsx",index_col=0)


# In[4]:


rng = np.random.default_rng(24)


# In[5]:


checkcount = np.load("LiO/STO-3G/L1/LiO_STO-3G_L1_real_ibm_quebec_LUCJ_counts.npz")
bitstring_matrix_full, probs_arr_full = checkcount['bitstring_matrix_full'], checkcount['probs_arr_full']


# In[6]:


bitstring_matrix_full[np.argmax(probs_arr_full)].astype(int)


# In[7]:


# rowdict = diatomic_params[(diatomic_params['name']=="NN")&(diatomic_params['basis']=="STO-3G")].loc[33].to_dict()
rowdict = diatomic_params[(diatomic_params['name']=="LiO")&(diatomic_params['basis']=="STO-3G")].loc[32].to_dict()
# rowdict = diatomic_params[(diatomic_params['name']=="NN")&(diatomic_params['basis']=="STO-3G")].loc[33].to_dict()
structure = str(rowdict['structure'])
basis = str(rowdict['basis'])
sym = str(rowdict['sym'])
spin_sq = int(rowdict['spin_sq'])
charge = int(rowdict['charge'])
n_froz  = int(rowdict['n_froz'])
active_space = eval(rowdict['active_space'])
name = os.path.basename(structure).replace(".xyz","")
totalspin = spin_sq / 2

sci_solver = partial(solve_sci_batch, spin_sq=totalspin * (totalspin + 1))
# sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)


name_basis_path = os.path.join(name,basis)


if os.path.exists(name) is False:
    os.mkdir(name)
if os.path.exists(name_basis_path) is False:
    os.mkdir(name_basis_path)

distributed = False
layers = 1

# for distributed, layers in product([False,True],range(1,5,2)):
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


# if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
general_name = initlucj(runjobs=False,postprocess=False)

counts = np.load(os.path.join(name_basis_layer_path,counts))
bitstring_matrix_full = counts['bitstring_matrix_full']
probs_arr_full = counts['probs_arr_full']


bit_array = BitArray.from_bool_array(bitstring_matrix_full)     

list_samples_per_batch = [50, 200, 400, 600,5000]
result_history = []


# SQD options
max_iterations = 5

# Eigenstate solver options
num_batches = 15
max_davidson_cycles = 200

energies = []
subspace_dimensions = []
if spin_sq == 0:
    symmetrize_spin = True
else:
    symmetrize_spin = False

Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
for samples_per_batch in list_samples_per_batch:
    result = diagonalize_fermionic_hamiltonian(
        initlucj.hcore,
        initlucj.eri,
        bit_array,
        samples_per_batch=samples_per_batch,
        norb=initlucj.num_orbitals,
        nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
        num_batches=num_batches,
        max_iterations=max_iterations,
        sci_solver=sci_solver,
        symmetrize_spin=symmetrize_spin,
        initial_occupancies=(occ_a,occ_b),                    
        seed=12345,
        # callback=callback,
    )
    energies.append(result.energy)
    print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
    print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
    subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))

exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# Data for energies plot
x1 = subspace_dimensions 
y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
print(subspace_dimensions,y1)
fig, axs = plt.subplots(1, 1, figsize=(12, 6))

# Plot energies
axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
axs.set_xticks(x1)
axs.set_xticklabels(x1)

axs.axhline(y=0, color="red", linestyle="--", label="Exact")
axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
axs.set_xlabel("Subspace dimension")
axs.set_ylabel("Energy (Ha)")
axs.legend()


plt.tight_layout()
plt.show()


# In[8]:


# rowdict = diatomic_params[(diatomic_params['name']=="LiO")&(diatomic_params['basis']=="STO-3G")].loc[32].to_dict()
# structure = str(rowdict['structure'])
# basis = str(rowdict['basis'])
# sym = str(rowdict['sym'])
# spin_sq = int(rowdict['spin_sq'])
# charge = int(rowdict['charge'])
# n_froz  = int(rowdict['n_froz'])
# active_space = eval(rowdict['active_space'])
# name = os.path.basename(structure).replace(".xyz","")
# totalspin = spin_sq / 2
# 
# sci_solver = partial(solve_sci_batch, spin_sq=totalspin * (totalspin + 1))
# # sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
# 
# 
# name_basis_path = os.path.join(name,basis)
# 
# 
# if os.path.exists(name) is False:
#     os.mkdir(name)
# if os.path.exists(name_basis_path) is False:
#     os.mkdir(name_basis_path)
# 
# distributed = False
# layers = 1
# 
# # for distributed, layers in product([False,True],range(1,5,2)):
# name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
# if os.path.exists(name_basis_layer_path) is False:
#     os.mkdir(name_basis_layer_path)
# print(distributed, layers)
# if distributed:
#     pattern = 'alltoall'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
# else:
#     pattern = 'heavyhex'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
# 
# initlucj = LUCJ(structure, 
#                 basis,
#                 sym, 
#                 n_froz = n_froz, 
#                 active_space=active_space, 
#                 n_electrons = None, 
#                 n_orbitals=None, 
#                 spin_sq = spin_sq, 
#                 charge=charge, 
#                 pattern = pattern, 
#                 layers = layers,
#                 device = 'real',
#                 shots = 10_000, 
#                 optimization_level = 3, 
#                 channel='ibm_quantum_platform',
#                 instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
#                 distributed=distributed, 
#                 backend_name='ibm_quebec', 
#                 samples_per_batch = 5000,
#                 max_iterations=10,
#                 num_batches=5,
#                 save_molden=False,
#             verbose=False)
# 
# 
# # if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
# general_name = initlucj(runjobs=False,postprocess=False)
# 
# counts = np.load(os.path.join(name_basis_layer_path,counts))
# bitstring_matrix_full = counts['bitstring_matrix_full']
# probs_arr_full = counts['probs_arr_full']
# 
# 
# bit_array = BitArray.from_bool_array(bitstring_matrix_full)     
# 
# list_samples_per_batch = [50, 200, 400, 600,5000]
# result_history = []
# 
# 
# # SQD options
# max_iterations = 5
# 
# # Eigenstate solver options
# num_batches = 15
# max_davidson_cycles = 200
# 
# energies = []
# subspace_dimensions = []
# if spin_sq == 0:
#     symmetrize_spin = True
# else:
#     symmetrize_spin = False
# 
# Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
# occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
# occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
# for samples_per_batch in list_samples_per_batch:
#     result = diagonalize_fermionic_hamiltonian(
#         initlucj.hcore,
#         initlucj.eri,
#         bit_array,
#         samples_per_batch=samples_per_batch,
#         norb=initlucj.num_orbitals,
#         nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
#         num_batches=num_batches,
#         max_iterations=max_iterations,
#         sci_solver=sci_solver,
#         symmetrize_spin=symmetrize_spin,
#         initial_occupancies=(occ_a,occ_b),                    
#         seed=12345,
#         # callback=callback,
#     )
#     energies.append(result.energy)
#     # print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
#     # print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
#     subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))
# 
# exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
# # print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# # Data for energies plot
# x1 = subspace_dimensions 
# y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
# # print(subspace_dimensions,y1)
# fig, axs = plt.subplots(1, 1, figsize=(12, 6))
# 
# # Plot energies
# axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
# axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
# axs.set_xticks(x1)
# axs.set_xticklabels(x1)
# 
# axs.axhline(y=0, color="red", linestyle="--", label="Exact")
# axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
# axs.set_xlabel("Subspace dimension")
# axs.set_ylabel("Energy (Ha)")
# axs.legend()
# 
# 
# plt.tight_layout()
# plt.show()
# 
# 
# # In[ ]:
# 
# 
# 
# 
# 
# # In[13]:
# 
# 
# np.isclose(np.round(0.75),1)
# 
# 
# # In[ ]:
# 
# 
# rowdict = diatomic_params[(diatomic_params['name']=="LiO")&(diatomic_params['basis']=="STO-3G")].loc[32].to_dict()
# structure = str(rowdict['structure'])
# basis = str(rowdict['basis'])
# sym = str(rowdict['sym'])
# spin_sq = int(rowdict['spin_sq'])
# charge = int(rowdict['charge'])
# n_froz  = int(rowdict['n_froz'])
# active_space = eval(rowdict['active_space'])
# name = os.path.basename(structure).replace(".xyz","")
# totalspin = spin_sq / 2
# 
# # sci_solver = partial(solve_sci_batch, spin_sq=totalspin * (totalspin + 1))
# # sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
# 
# 
# name_basis_path = os.path.join(name,basis)
# 
# 
# if os.path.exists(name) is False:
#     os.mkdir(name)
# if os.path.exists(name_basis_path) is False:
#     os.mkdir(name_basis_path)
# 
# distributed = False
# layers = 1
# 
# # for distributed, layers in product([False,True],range(1,5,2)):
# name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
# if os.path.exists(name_basis_layer_path) is False:
#     os.mkdir(name_basis_layer_path)
# print(distributed, layers)
# if distributed:
#     pattern = 'alltoall'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
# else:
#     pattern = 'heavyhex'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
# 
# initlucj = LUCJ(structure, 
#                 basis,
#                 sym, 
#                 n_froz = n_froz, 
#                 active_space=active_space, 
#                 n_electrons = None, 
#                 n_orbitals=None, 
#                 spin_sq = spin_sq, 
#                 charge=charge, 
#                 pattern = pattern, 
#                 layers = layers,
#                 device = 'real',
#                 shots = 10_000, 
#                 optimization_level = 3, 
#                 channel='ibm_quantum_platform',
#                 instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
#                 distributed=distributed, 
#                 backend_name='ibm_quebec', 
#                 samples_per_batch = 5000,
#                 max_iterations=10,
#                 num_batches=5,
#                 save_molden=False,
#             verbose=False)
# 
# 
# # if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
# general_name = initlucj(runjobs=False,postprocess=False)
# 
# counts = np.load(os.path.join(name_basis_layer_path,counts))
# bitstring_matrix_full = counts['bitstring_matrix_full']
# probs_arr_full = counts['probs_arr_full']
# 
# 
# bit_array = BitArray.from_bool_array(bitstring_matrix_full)     
# 
# list_samples_per_batch = [50, 200, 400, 600,5000]
# result_history = []
# 
# 
# # SQD options
# max_iterations = 5
# 
# # Eigenstate solver options
# num_batches = 15
# max_davidson_cycles = 200
# 
# energies = []
# subspace_dimensions = []
# if spin_sq == 0:
#     symmetrize_spin = True
# else:
#     symmetrize_spin = False
# 
# Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
# occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
# occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
# for samples_per_batch in list_samples_per_batch:
#     result = diagonalize_fermionic_hamiltonian(
#         initlucj.hcore,
#         initlucj.eri,
#         bit_array,
#         samples_per_batch=samples_per_batch,
#         norb=initlucj.num_orbitals,
#         nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
#         num_batches=num_batches,
#         max_iterations=max_iterations,
#         sci_solver=None,
#         symmetrize_spin=symmetrize_spin,
#         initial_occupancies=(occ_a,occ_b),                    
#         seed=12345,
#         # callback=callback,
#     )
#     energies.append(result.energy)
#     print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
#     print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
#     subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))
# 
# exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
# print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# # Data for energies plot
# x1 = subspace_dimensions 
# y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
# print(subspace_dimensions,y1)
# fig, axs = plt.subplots(1, 1, figsize=(12, 6))
# 
# # Plot energies
# axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
# axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
# axs.set_xticks(x1)
# axs.set_xticklabels(x1)
# 
# axs.axhline(y=0, color="red", linestyle="--", label="Exact")
# axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
# axs.set_xlabel("Subspace dimension")
# axs.set_ylabel("Energy (Ha)")
# axs.legend()
# 
# 
# plt.tight_layout()
# plt.show()
# 
# 
# # In[ ]:
# 
# 
# diatomic_params[(diatomic_params['name']=="NN")&(diatomic_params['basis']=="STO-3G")]
# 
# 
# # In[ ]:
# 
# 
# rowdict = diatomic_params[(diatomic_params['name']=="NN")&(diatomic_params['basis']=="STO-3G")].loc[33].to_dict()
# structure = str(rowdict['structure'])
# basis = str(rowdict['basis'])
# sym = str(rowdict['sym'])
# spin_sq = int(rowdict['spin_sq'])
# charge = int(rowdict['charge'])
# n_froz  = int(rowdict['n_froz'])
# active_space = eval(rowdict['active_space'])
# name = os.path.basename(structure).replace(".xyz","")
# totalspin = spin_sq / 2
# 
# sci_solver = partial(solve_sci_batch, spin_sq=totalspin * (totalspin + 1))
# # sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
# 
# 
# name_basis_path = os.path.join(name,basis)
# 
# 
# if os.path.exists(name) is False:
#     os.mkdir(name)
# if os.path.exists(name_basis_path) is False:
#     os.mkdir(name_basis_path)
# 
# distributed = False
# layers = 1
# 
# # for distributed, layers in product([False,True],range(1,5,2)):
# name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
# if os.path.exists(name_basis_layer_path) is False:
#     os.mkdir(name_basis_layer_path)
# print(distributed, layers)
# if distributed:
#     pattern = 'alltoall'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
# else:
#     pattern = 'heavyhex'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
# 
# initlucj = LUCJ(structure, 
#                 basis,
#                 sym, 
#                 n_froz = n_froz, 
#                 active_space=active_space, 
#                 n_electrons = None, 
#                 n_orbitals=None, 
#                 spin_sq = spin_sq, 
#                 charge=charge, 
#                 pattern = pattern, 
#                 layers = layers,
#                 device = 'real',
#                 shots = 10_000, 
#                 optimization_level = 3, 
#                 channel='ibm_quantum_platform',
#                 instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
#                 distributed=distributed, 
#                 backend_name='ibm_quebec', 
#                 samples_per_batch = 5000,
#                 max_iterations=10,
#                 num_batches=5,
#                 save_molden=False,
#             verbose=False)
# 
# 
# # if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
# general_name = initlucj(runjobs=False,postprocess=False)
# 
# counts = np.load(os.path.join(name_basis_layer_path,counts))
# bitstring_matrix_full = counts['bitstring_matrix_full']
# probs_arr_full = counts['probs_arr_full']
# 
# 
# bit_array = BitArray.from_bool_array(bitstring_matrix_full)     
# 
# list_samples_per_batch = [50, 200, 400, 600,5000]
# result_history = []
# 
# 
# # SQD options
# max_iterations = 5
# 
# # Eigenstate solver options
# num_batches = 15
# max_davidson_cycles = 200
# 
# energies = []
# subspace_dimensions = []
# if spin_sq == 0:
#     symmetrize_spin = True
# else:
#     symmetrize_spin = False
# 
# Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
# occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
# occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
# for samples_per_batch in list_samples_per_batch:
#     result = diagonalize_fermionic_hamiltonian(
#         initlucj.hcore,
#         initlucj.eri,
#         bit_array,
#         samples_per_batch=samples_per_batch,
#         norb=initlucj.num_orbitals,
#         nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
#         num_batches=num_batches,
#         max_iterations=max_iterations,
#         sci_solver=sci_solver,
#         symmetrize_spin=symmetrize_spin,
#         initial_occupancies=(occ_a,occ_b),                    
#         seed=12345,
#         # callback=callback,
#     )
#     energies.append(result.energy)
#     print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
#     print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
#     subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))
# 
# exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
# print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# # Data for energies plot
# x1 = subspace_dimensions 
# y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
# print(subspace_dimensions,y1)
# fig, axs = plt.subplots(1, 1, figsize=(12, 6))
# 
# # Plot energies
# axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
# axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
# axs.set_xticks(x1)
# axs.set_xticklabels(x1)
# 
# axs.axhline(y=0, color="red", linestyle="--", label="Exact")
# axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
# axs.set_xlabel("Subspace dimension")
# axs.set_ylabel("Energy (Ha)")
# axs.legend()
# 
# 
# plt.tight_layout()
# plt.show()
# 
# 
# # In[ ]:
# 
# 
# rowdict = diatomic_params[(diatomic_params['name']=="LiO")&(diatomic_params['basis']=="STO-3G")].loc[32].to_dict()
# structure = str(rowdict['structure'])
# basis = str(rowdict['basis'])
# sym = str(rowdict['sym'])
# spin_sq = int(rowdict['spin_sq'])
# charge = int(rowdict['charge'])
# n_froz  = int(rowdict['n_froz'])
# active_space = eval(rowdict['active_space'])
# name = os.path.basename(structure).replace(".xyz","")
# totalspin = spin_sq / 2
# 
# # sci_solver = partial(solve_sci_batch, spin_sq=totalspin * (totalspin + 1))
# sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
# 
# 
# name_basis_path = os.path.join(name,basis)
# 
# 
# if os.path.exists(name) is False:
#     os.mkdir(name)
# if os.path.exists(name_basis_path) is False:
#     os.mkdir(name_basis_path)
# 
# distributed = False
# layers = 1
# 
# # for distributed, layers in product([False,True],range(1,5,2)):
# name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
# if os.path.exists(name_basis_layer_path) is False:
#     os.mkdir(name_basis_layer_path)
# print(distributed, layers)
# if distributed:
#     pattern = 'alltoall'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
# else:
#     pattern = 'heavyhex'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
# 
# initlucj = LUCJ(structure, 
#                 basis,
#                 sym, 
#                 n_froz = n_froz, 
#                 active_space=active_space, 
#                 n_electrons = None, 
#                 n_orbitals=None, 
#                 spin_sq = spin_sq, 
#                 charge=charge, 
#                 pattern = pattern, 
#                 layers = layers,
#                 device = 'real',
#                 shots = 10_000, 
#                 optimization_level = 3, 
#                 channel='ibm_quantum_platform',
#                 instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
#                 distributed=distributed, 
#                 backend_name='ibm_quebec', 
#                 samples_per_batch = 5000,
#                 max_iterations=10,
#                 num_batches=5,
#                 save_molden=False,
#             verbose=False)
# 
# 
# # if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
# general_name = initlucj(runjobs=False,postprocess=False)
# 
# counts = np.load(os.path.join(name_basis_layer_path,counts))
# bitstring_matrix_full = counts['bitstring_matrix_full']
# probs_arr_full = counts['probs_arr_full']
# 
# 
# bit_array = BitArray.from_bool_array(bitstring_matrix_full)     
# 
# list_samples_per_batch = [50, 200, 400, 600,5000]
# result_history = []
# 
# 
# # SQD options
# max_iterations = 5
# 
# # Eigenstate solver options
# num_batches = 15
# max_davidson_cycles = 200
# 
# energies = []
# subspace_dimensions = []
# if spin_sq == 0:
#     symmetrize_spin = True
# else:
#     symmetrize_spin = False
# 
# Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
# occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
# occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
# for samples_per_batch in list_samples_per_batch:
#     result = diagonalize_fermionic_hamiltonian(
#         initlucj.hcore,
#         initlucj.eri,
#         bit_array,
#         samples_per_batch=samples_per_batch,
#         norb=initlucj.num_orbitals,
#         nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
#         num_batches=num_batches,
#         max_iterations=max_iterations,
#         sci_solver=sci_solver,
#         symmetrize_spin=symmetrize_spin,
#         initial_occupancies=(occ_a,occ_b),                    
#         seed=12345,
#         # callback=callback,
#     )
#     energies.append(result.energy)
#     print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
#     print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
#     subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))
# 
# exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
# print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# # Data for energies plot
# x1 = subspace_dimensions 
# y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
# print(subspace_dimensions,y1)
# fig, axs = plt.subplots(1, 1, figsize=(12, 6))
# 
# # Plot energies
# axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
# axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
# axs.set_xticks(x1)
# axs.set_xticklabels(x1)
# 
# axs.axhline(y=0, color="red", linestyle="--", label="Exact")
# axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
# axs.set_xlabel("Subspace dimension")
# axs.set_ylabel("Energy (Ha)")
# axs.legend()
# 
# 
# plt.tight_layout()
# plt.show()
# 
# 
# # In[ ]:
# 
# 
# 
# 
# 
# # In[ ]:
# 
# 
# rowdict = diatomic_params[(diatomic_params['name']=="LiO")&(diatomic_params['basis']=="STO-3G")].loc[32].to_dict()
# structure = str(rowdict['structure'])
# basis = str(rowdict['basis'])
# sym = str(rowdict['sym'])
# spin_sq = int(rowdict['spin_sq'])
# charge = int(rowdict['charge'])
# n_froz  = int(rowdict['n_froz'])
# active_space = eval(rowdict['active_space'])
# name = os.path.basename(structure).replace(".xyz","")
# totalspin = spin_sq / 2
# 
# from qiskit_addon_dice_solver import solve_sci_batch
# sci_solver = partial(solve_sci_batch, spin_sq=totalspin * (totalspin + 1),mpirun_options="--oversubscribe -n 8",temp_dir='./',clean_temp_dir=False)
# # sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
# 
# 
# name_basis_path = os.path.join(name,basis)
# 
# 
# if os.path.exists(name) is False:
#     os.mkdir(name)
# if os.path.exists(name_basis_path) is False:
#     os.mkdir(name_basis_path)
# 
# distributed = False
# layers = 1
# 
# # for distributed, layers in product([False,True],range(1,5,2)):
# name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
# if os.path.exists(name_basis_layer_path) is False:
#     os.mkdir(name_basis_layer_path)
# print(distributed, layers)
# if distributed:
#     pattern = 'alltoall'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
# else:
#     pattern = 'heavyhex'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
# 
# initlucj = LUCJ(structure, 
#                 basis,
#                 sym, 
#                 n_froz = n_froz, 
#                 active_space=active_space, 
#                 n_electrons = None, 
#                 n_orbitals=None, 
#                 spin_sq = spin_sq, 
#                 charge=charge, 
#                 pattern = pattern, 
#                 layers = layers,
#                 device = 'real',
#                 shots = 10_000, 
#                 optimization_level = 3, 
#                 channel='ibm_quantum_platform',
#                 instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
#                 distributed=distributed, 
#                 backend_name='ibm_quebec', 
#                 samples_per_batch = 5000,
#                 max_iterations=10,
#                 num_batches=5,
#                 save_molden=False,
#             verbose=False)
# 
# 
# # if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
# general_name = initlucj(runjobs=False,postprocess=False)
# 
# counts = np.load(os.path.join(name_basis_layer_path,counts))
# bitstring_matrix_full = counts['bitstring_matrix_full']
# probs_arr_full = counts['probs_arr_full']
# 
# 
# bit_array = BitArray.from_bool_array(bitstring_matrix_full)     
# 
# list_samples_per_batch = [50, 200, 400, 600,5000]
# result_history = []
# 
# 
# # SQD options
# max_iterations = 5
# 
# # Eigenstate solver options
# num_batches = 15
# max_davidson_cycles = 200
# 
# energies = []
# subspace_dimensions = []
# if spin_sq == 0:
#     symmetrize_spin = True
# else:
#     symmetrize_spin = False
# 
# Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
# occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
# occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
# for samples_per_batch in list_samples_per_batch:
#     result = diagonalize_fermionic_hamiltonian(
#         initlucj.hcore,
#         initlucj.eri,
#         bit_array,
#         samples_per_batch=samples_per_batch,
#         norb=initlucj.num_orbitals,
#         nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
#         num_batches=num_batches,
#         max_iterations=max_iterations,
#         sci_solver=sci_solver,
#         symmetrize_spin=symmetrize_spin,
#         initial_occupancies=(occ_a,occ_b),                    
#         seed=12345,
#         # callback=callback,
#     )
#     energies.append(result.energy)
#     print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
#     print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
#     subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))
# 
# exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
# print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# # Data for energies plot
# x1 = subspace_dimensions 
# y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
# print(subspace_dimensions,y1)
# fig, axs = plt.subplots(1, 1, figsize=(12, 6))
# 
# # Plot energies
# axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
# axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
# axs.set_xticks(x1)
# axs.set_xticklabels(x1)
# 
# axs.axhline(y=0, color="red", linestyle="--", label="Exact")
# axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
# axs.set_xlabel("Subspace dimension")
# axs.set_ylabel("Energy (Ha)")
# axs.legend()
# 
# 
# plt.tight_layout()
# plt.show()
# 
# 
# # In[ ]:
# 
# 
# rowdict = diatomic_params[(diatomic_params['name']=="LiO")&(diatomic_params['basis']=="STO-3G")].loc[32].to_dict()
# structure = str(rowdict['structure'])
# basis = str(rowdict['basis'])
# sym = str(rowdict['sym'])
# spin_sq = int(rowdict['spin_sq'])
# charge = int(rowdict['charge'])
# n_froz  = int(rowdict['n_froz'])
# active_space = eval(rowdict['active_space'])
# name = os.path.basename(structure).replace(".xyz","")
# totalspin = spin_sq / 2
# 
# from qiskit_addon_dice_solver import solve_sci_batch
# sci_solver = partial(solve_sci_batch, spin_sq=spin_sq,mpirun_options="--oversubscribe -n 8",temp_dir='./',clean_temp_dir=False)
# # sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
# 
# 
# name_basis_path = os.path.join(name,basis)
# 
# 
# if os.path.exists(name) is False:
#     os.mkdir(name)
# if os.path.exists(name_basis_path) is False:
#     os.mkdir(name_basis_path)
# 
# distributed = False
# layers = 1
# 
# # for distributed, layers in product([False,True],range(1,5,2)):
# name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")
# if os.path.exists(name_basis_layer_path) is False:
#     os.mkdir(name_basis_layer_path)
# print(distributed, layers)
# if distributed:
#     pattern = 'alltoall'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_FCIDUMP"
# else:
#     pattern = 'heavyhex'
#     counts = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_counts.npz"
#     FCIDUMP = f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_FCIDUMP"
# 
# initlucj = LUCJ(structure, 
#                 basis,
#                 sym, 
#                 n_froz = n_froz, 
#                 active_space=active_space, 
#                 n_electrons = None, 
#                 n_orbitals=None, 
#                 spin_sq = spin_sq, 
#                 charge=charge, 
#                 pattern = pattern, 
#                 layers = layers,
#                 device = 'real',
#                 shots = 10_000, 
#                 optimization_level = 3, 
#                 channel='ibm_quantum_platform',
#                 instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
#                 distributed=distributed, 
#                 backend_name='ibm_quebec', 
#                 samples_per_batch = 5000,
#                 max_iterations=10,
#                 num_batches=5,
#                 save_molden=False,
#             verbose=False)
# 
# 
# # if os.path.exists(os.path.join(name_basis_layer_path,counts)) is False:
# general_name = initlucj(runjobs=False,postprocess=False)
# 
# counts = np.load(os.path.join(name_basis_layer_path,counts))
# bitstring_matrix_full = counts['bitstring_matrix_full']
# probs_arr_full = counts['probs_arr_full']
# 
# 
# bit_array = BitArray.from_bool_array(bitstring_matrix_full)     
# 
# list_samples_per_batch = [50, 200, 400, 600,5000]
# result_history = []
# 
# 
# # SQD options
# max_iterations = 5
# 
# # Eigenstate solver options
# num_batches = 15
# max_davidson_cycles = 200
# 
# energies = []
# subspace_dimensions = []
# if spin_sq == 0:
#     symmetrize_spin = True
# else:
#     symmetrize_spin = False
# 
# Nmax = comb(initlucj.num_orbitals,initlucj.num_elec_a)*comb(initlucj.num_orbitals,initlucj.num_elec_b)
# occ_a = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_a[-initlucj.num_elec_a:] = np.ones(initlucj.num_elec_a,dtype=int)
# occ_b = np.zeros(initlucj.num_orbitals,dtype=int)
# occ_b[-initlucj.num_elec_b:] = np.ones(initlucj.num_elec_b,dtype=int)    
# for samples_per_batch in list_samples_per_batch:
#     result = diagonalize_fermionic_hamiltonian(
#         initlucj.hcore,
#         initlucj.eri,
#         bit_array,
#         samples_per_batch=samples_per_batch,
#         norb=initlucj.num_orbitals,
#         nelec=(initlucj.num_elec_a, initlucj.num_elec_b),
#         num_batches=num_batches,
#         max_iterations=max_iterations,
#         sci_solver=sci_solver,
#         symmetrize_spin=symmetrize_spin,
#         initial_occupancies=(occ_a,occ_b),                    
#         seed=12345,
#         # callback=callback,
#     )
#     energies.append(result.energy)
#     print(samples_per_batch,result.energy + initlucj.nuclear_repulsion_energy )
#     print(spin_sq,result.sci_state.spin_square(),symmetrize_spin)
#     subspace_dimensions.append(np.prod(result.sci_state.amplitudes.shape))
# 
# exact_energy = refDF.loc[(refDF['Name']==name)&(refDF['Basis Set']==basis)&(refDF['Method']=='CASCI'),'Energy'].values
# print(energies+initlucj.nuclear_repulsion_energy,exact_energy)
# # Data for energies plot
# x1 = subspace_dimensions 
# y1 = ((np.array(energies) + initlucj.nuclear_repulsion_energy) - exact_energy)*1e3
# print(subspace_dimensions,y1)
# fig, axs = plt.subplots(1, 1, figsize=(12, 6))
# 
# # Plot energies
# axs.plot(x1, y1, marker=".", markersize=20, label="Estimated")
# axs.scatter(Nmax,0,label=f'Max Dim = {Nmax}',marker='x',color='k')
# axs.set_xticks(x1)
# axs.set_xticklabels(x1)
# 
# axs.axhline(y=0, color="red", linestyle="--", label="Exact")
# axs.set_title(f"Approximated Ground State Energy vs subspace dimension ({name} {basis} {layers} {distributed})")
# axs.set_xlabel("Subspace dimension")
# axs.set_ylabel("Energy (Ha)")
# axs.legend()
# 
# 
# plt.tight_layout()
# plt.show()
# 
# 
# # In[ ]:
# 
# 
# np.isclose(nuclear_repulsion_energy,nucrep)
# 
# 
# # In[ ]:
# 
# 
# cas.e_tot
# 
# 
# # In[ ]:
# 
# 
# refFCIE[(refFCIE['Molecule']=='BB')&(refFCIE['Basis']=='STO-3G')]['Energy'].values[0]
# 
# 
# # In[ ]:
# 
# 
# meta.keys()
# 
# 
# # In[ ]:
# 
# 
# 
# 
