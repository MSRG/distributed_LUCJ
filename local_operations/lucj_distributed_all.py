#!/usr/bin/env python
# coding: utf-8

# In[2]:


import sys
# !{sys.executable} -m pip install qiskit-addon-cutting
import pyscf
import pyscf.cc
import pyscf.mcscf
import ffsim
from qiskit import QuantumCircuit, QuantumRegister
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit import QuantumCircuit, transpile
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.primitives import StatevectorSampler
from qiskit_ibm_runtime import SamplerV2 as Sampler
from qiskit.visualization import plot_circuit_layout
from qiskit_aer import AerSimulator
from qiskit.transpiler import CouplingMap
from qiskit_ibm_runtime.fake_provider import FakeQuebec
import matplotlib.pyplot as plt
import numpy as np
from itertools import combinations
import pandas as pd
import networkx as nx
from pyscf.tools import molden


# In[ ]:


basis = "STO-6G"
# basis = "STO-3G"

# Specify molecule properties
open_shell = False
spin_sq = 0

# Build N2 molecule
mol = pyscf.gto.Mole()
mol.build(
    atom='../experiments/molecules/hydrogen_chains/H18.xyz',
    basis=basis,
)

# Define active space
n_frozen = 0

# mol = pyscf.gto.Mole()
# mol.build(
#     atom=[["H", (0, 0, 0)], ["H", (0.74, 0, 0)]],
#     # basis="sto-3g",
#     basis="6-31g",
#     symmetry="Dooh",
#     spin = 0
# )
# Define active space
# n_frozen=0


# active_space = range(2, 10)

# Get molecular integrals
scf = pyscf.scf.RHF(mol).run()



num_orbitals = 18
n_electrons = 18
num_elec_a = (n_electrons + mol.spin) // 2
num_elec_b = (n_electrons - mol.spin) // 2
print(f"CAS({num_elec_a+num_elec_b},{num_orbitals})\nalpha={num_elec_a}\nbeta={num_elec_b}")

cas = pyscf.mcscf.CASCI(scf, num_orbitals, (num_elec_a, num_elec_b))
# cas = pyscf.mcscf.CASCI(scf, num_orbitals, num_elec_a+num_elec_b)
active_space = list(range(cas.ncore,cas.ncore+cas.ncas))
# cas = pyscf.mcscf.CASCI(scf, 6, (3,3))
# print(num_orbitals, (num_elec_a, num_elec_b))
mo = cas.sort_mo(active_space, base=0)
hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals)

# Compute exact energy
exact_energy = cas.run().e_tot




# Get CCSD t2 amplitudes for initializing the ansatz
ccsd = pyscf.cc.CCSD(
    scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]
).run()
t1 = ccsd.t1
t2 = ccsd.t2

n_reps = 1
alpha_alpha_indices = [(p, p + 1) for p in range(num_orbitals - 1)]

# Heavy-hex interaction
# alpha_beta_indices = [(p, p) for p in range(0, num_orbitals, 4)]

# Local operations interation
alpha_beta_indices = [(p, p) for p in range(0, num_orbitals)]
ucj_op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
    t2=t2,
    t1=t1,
    n_reps=n_reps,
    interaction_pairs=(alpha_alpha_indices, alpha_beta_indices),
)

nelec = (num_elec_a, num_elec_b)


# In[ ]:


# create an empty quantum circuit
qubits = QuantumRegister(2 * num_orbitals, name="q")
circuit = QuantumCircuit(qubits)

# prepare Hartree-Fock state as the reference state and append it to the quantum circuit
circuit.append(ffsim.qiskit.PrepareHartreeFockJW(num_orbitals, nelec), qubits)

# apply the UCJ operator to the reference state
circuit.append(ffsim.qiskit.UCJOpSpinBalancedJW(ucj_op), qubits)
# circuit.measure_all()


# In[ ]:


circuit.decompose(reps=2).draw('mpl',fold=-1)


# In[ ]:


[(x.operation.params,x.qubits) for x in circuit.decompose(reps=2).data if x.operation.name == 'cp']


# In[ ]:


circuit.decompose(reps=2).num_nonlocal_gates()


# In[ ]:


from qiskit_addon_cutting.automated_cut_finding import (
    find_cuts,
    OptimizationParameters,
    DeviceConstraints,
)

# Specify settings for the cut-finding optimizer
optimization_settings = OptimizationParameters(seed=111)

# Specify the size of the QPUs available
device_constraints = DeviceConstraints(qubits_per_subcircuit=num_orbitals)

cut_circuit, metadata = find_cuts(circuit.decompose(reps=2), optimization_settings, device_constraints)
print(
    f'Found solution using {len(metadata["cuts"])} cuts with a sampling '
    f'overhead of {metadata["sampling_overhead"]}.\n'
    f'Lowest cost solution found: {metadata["minimum_reached"]}.'
)
for cut in metadata["cuts"]:
    print(f"{cut[0]} at circuit instruction index {cut[1]}")
cut_circuit.draw("mpl", scale=1, fold=-1)


# In[ ]:


from qiskit_addon_cutting import cut_wires, expand_observables
from qiskit.quantum_info import SparsePauliOp

# observable.paulis needs to be measure_all() aka classical bits, not Paulis... 
qc_w_ancilla = cut_wires(cut_circuit)
observable = SparsePauliOp(['Z'*2*num_orbitals])

observables_expanded = expand_observables(observable.paulis, cut_circuit, qc_w_ancilla)
qc_w_ancilla.draw("mpl", scale=0.8, fold=-1)


# In[ ]:


from qiskit_addon_cutting import partition_problem

partitioned_problem = partition_problem(
    circuit=qc_w_ancilla, observables=observables_expanded
)
subcircuits = partitioned_problem.subcircuits
subobservables = partitioned_problem.subobservables
print(
    f"Sampling overhead: {np.prod([basis.overhead for basis in partitioned_problem.bases])}"
)


# In[ ]:


from qiskit_addon_cutting import generate_cutting_experiments

subexperiments, coefficients = generate_cutting_experiments(
    circuits=subcircuits, observables=subobservables, num_samples=1_000
)
print(
    f"{len(subexperiments[0]) + len(subexperiments[1])} total subexperiments to run on backend."
)


# In[ ]:


subexperiments[0][0].draw("mpl", style="iqp", scale=0.8,fold=40)


# In[ ]:


subexperiments[1][0].draw("mpl", style="iqp", scale=0.8,fold=40)


# In[ ]:


from qiskit_ibm_runtime import QiskitRuntimeService
from qiskit_ibm_runtime.fake_provider import FakeQuebec
service = QiskitRuntimeService(
    channel='ibm_quantum',
    instance='pinq-quebec-hub/univ-toronto/default'
)





# service = QiskitRuntimeService(
#     channel='ibm_quantum',
#     instance='ibm-q/open/main',
# )

backend = service.least_busy(operational=True, simulator=False, min_num_qubits=127)

# backend = FakeQuebec()
# backend = AerSimulator.from_backend(backend)
# print(backend)


# In[ ]:


qubit_coordinates_map =[
        [0, 0],
        [0, 1],
        [0, 2],
        [0, 3],
        [0, 4],
        [0, 5],
        [0, 6],
        [0, 7],
        [0, 8],
        [0, 9],
        [0, 10],
        [0, 11],
        [0, 12],
        [0, 13],
        [1, 0],
        [1, 4],
        [1, 8],
        [1, 12],
        [2, 0],
        [2, 1],
        [2, 2],
        [2, 3],
        [2, 4],
        [2, 5],
        [2, 6],
        [2, 7],
        [2, 8],
        [2, 9],
        [2, 10],
        [2, 11],
        [2, 12],
        [2, 13],
        [2, 14],
        [3, 2],
        [3, 6],
        [3, 10],
        [3, 14],
        [4, 0],
        [4, 1],
        [4, 2],
        [4, 3],
        [4, 4],
        [4, 5],
        [4, 6],
        [4, 7],
        [4, 8],
        [4, 9],
        [4, 10],
        [4, 11],
        [4, 12],
        [4, 13],
        [4, 14],
        [5, 0],
        [5, 4],
        [5, 8],
        [5, 12],
        [6, 0],
        [6, 1],
        [6, 2],
        [6, 3],
        [6, 4],
        [6, 5],
        [6, 6],
        [6, 7],
        [6, 8],
        [6, 9],
        [6, 10],
        [6, 11],
        [6, 12],
        [6, 13],
        [6, 14],
        [7, 2],
        [7, 6],
        [7, 10],
        [7, 14],
        [8, 0],
        [8, 1],
        [8, 2],
        [8, 3],
        [8, 4],
        [8, 5],
        [8, 6],
        [8, 7],
        [8, 8],
        [8, 9],
        [8, 10],
        [8, 11],
        [8, 12],
        [8, 13],
        [8, 14],
        [9, 0],
        [9, 4],
        [9, 8],
        [9, 12],
        [10, 0],
        [10, 1],
        [10, 2],
        [10, 3],
        [10, 4],
        [10, 5],
        [10, 6],
        [10, 7],
        [10, 8],
        [10, 9],
        [10, 10],
        [10, 11],
        [10, 12],
        [10, 13],
        [10, 14],
        [11, 2],
        [11, 6],
        [11, 10],
        [11, 14],
        [12, 1],
        [12, 2],
        [12, 3],
        [12, 4],
        [12, 5],
        [12, 6],
        [12, 7],
        [12, 8],
        [12, 9],
        [12, 10],
        [12, 11],
        [12, 12],
        [12, 13],
        [12, 14],
    ]


from qiskit.visualization import plot_coupling_map
 

coupling_map = backend.coupling_map.get_edges()

fig, ax = plt.subplots(1,1,figsize=(10,10))
plot_coupling_map(127,coupling_map=coupling_map,qubit_coordinates=qubit_coordinates_map,ax=ax)
plt.tight_layout()
# plt.savefig("couplingmap.png",dpi=300,bbox_inches='tight')
plt.show()


# In[ ]:


def heavy_hex_layout(cm,norbs):
    '''
    Maps to 127 heavy-hex device automatically given the number of orbitals

    parameters
    ----------
    cm: qiskit.transpiler.coupling.CouplingMap
        CouplingMap of the device
    norbs: int
        Number of spatial orbitals
        
    returns
    -------
    spin_a_layout: list
        Qubits for the alpha orbitals

    spin_b_layout: list
        Qubits for the beta orbitals
        
    '''
    G=nx.Graph(list(cm.get_edges()))
    alpha_path = []
    beta_path = []
    connectors = []
    # c: connector (coupling term)
    # a: alpha
    # b: beta
    for c in np.arange(0, 127, 21):
        if c == 0:
            c = 1
        edges = list(G.edges(c))
        if len(edges) >= 2:
            a = edges[0][1]
            b = edges[1][1]
            alpha_path.append(a)
            beta_path.append(b)
            connectors.append(c)
        else:
            print(f"Node {c} has fewer than 2 edges.")
    
    # (starting linker, ending linker)
    alpha_pairs = [(alpha_path[i], alpha_path[i+1]) for i in range(len(alpha_path)-1)]
    beta_pairs = [(beta_path[i], beta_path[i+1]) for i in range(len(beta_path)-1)]
    
    alpha_edge =[nx.shortest_path(G,u,v) for u,v in alpha_pairs]
    beta_edge =[nx.shortest_path(G,u,v) for u,v in beta_pairs]
    
    alpha_path_set = list(set(sum(alpha_edge,[])))
    beta_path_set = list(set(sum(beta_edge,[])))   
    
    # Need to include the number of spatial orbitals
    spin_a_layout, spin_b_layout = alpha_path_set[:norbs], beta_path_set[:norbs]
    return spin_a_layout, spin_b_layout

spin_a_layout, spin_b_layout = heavy_hex_layout(backend.coupling_map,num_orbitals)
initial_layout = spin_a_layout + spin_b_layout


# In[ ]:


len(initial_layout)


# In[ ]:





# In[ ]:





# In[ ]:


pass_manager = generate_preset_pass_manager(
    backend=backend,
    optimization_level=3,
    initial_layout=spin_a_layout+spin_b_layout, basis_gates = ['u','cx']
)


a_pass_manager = generate_preset_pass_manager(
    backend=backend,
    optimization_level=3,
    initial_layout=spin_a_layout, basis_gates = ['u','cx']
)

b_pass_manager = generate_preset_pass_manager(
    backend=backend,
    optimization_level=3,
    initial_layout=spin_b_layout, basis_gates = ['u','cx']
)


pass_manager.pre_init = ffsim.qiskit.PRE_INIT
a_pass_manager.pre_init = ffsim.qiskit.PRE_INIT
b_pass_manager.pre_init = ffsim.qiskit.PRE_INIT

pass_managers = {0:a_pass_manager,1:b_pass_manager}





isa_subexperiments = {label: pass_managers[label].run(partition_subexpts)
    for label, partition_subexpts in subexperiments.items()
    
}
# plot_circuit_layout(isa_subexperiments[0], backend,'physical')


# In[ ]:


from qiskit_ibm_runtime import SamplerV2, Batch

# Submit each partition's subexperiments to the Qiskit Runtime Sampler
# primitive, in a single batch so that the jobs will run back-to-back.
# with Batch(backend=backend) as batch:
#     sampler = SamplerV2(mode=batch)
#     jobs = {
#         label: sampler.run(subsystem_subexpts, shots=10*1024)
#         for label, subsystem_subexpts in isa_subexperiments.items()
#     }

# Retrieve results
# results = {label: job.result() for label, job in jobs.items()}

# STO-3G
# results = {0:service.job('czvckdnd8drg008hd3fg').result(),1:service.job('czvckednhqag008t8hxg').result()}    
# 6-31G
results = {0:service.job('czvd75crxz8g008ep170').result(),1:service.job('czvd774nhqag008t8p20').result()}    


# In[ ]:


counts = {label: [r.data['observable_measurements'].get_counts() for r in result] for label, result in results.items()}


# In[ ]:


from qiskit_addon_sqd.counts import counts_to_arrays

# Convert counts into bitstring and probability arrays


# # REINDEX alpha right of beta ($\beta_N, \ldots, \beta_1, \ldots, \alpha_N, \ldots, \alpha_1$)

# In[ ]:


a_res = results[0]
b_res = results[1]


# In[ ]:


len(results[0])


# In[ ]:


ab_counts = []
for a,b in zip(a_res,b_res):

    a_count = a.data['observable_measurements'].get_counts()
    b_count = b.data['observable_measurements'].get_counts()

    ab_count = {bk+ak:(av+bv)//2 for (ak,av),(bk,bv) in zip(a_count.items(),b_count.items())}
    ab_counts.append(ab_count)


# In[ ]:





# In[ ]:


np.argmax(np.array(coefficients)[:,0])


# In[ ]:


max(ab_counts[0].items(),key=lambda x: x[1])


# In[ ]:


bit_prob_full = []
for i in ab_counts:
    bit_prob_full.append(counts_to_arrays(i))


# Recall that the self-consistent configuration recovery is an iterative procedure that runs in a loop. In the following code cell, the first iteration of the loop simply uses the raw samples (after postselection on symmetries) as input to the diagonalization procedure to obtain an estimate of the average orbital occupancies. Later iterations of the loop use these occupancies to generate new configurations from raw samples that violate the symmetries. These configurations are collected and then subsampled to produce batches of configurations, which are then used to project the Hamiltonian and compute a ground state estimate with an eigenstate solver.
# 
# There are a few user-controlled options which are important for this technique:
# 
# * `iterations`: Number of iterations of the self-consistent recovery loop.
# * `n_batches`: Number of batches of configurations to subsample (this will be the number of separate calls to the eigenstate solver)
# * `samples_per_batch`: Number of unique configurations to include in each batch
# * `max_davidson_cycles`: Maximum number of Davidson cycles run by the eigenstate solver
# 

# In[ ]:


gs_string = (num_orbitals-num_elec_a)*'0'+num_elec_b*'1'+(num_orbitals-num_elec_a)*'0'+num_elec_a*'1'


# In[ ]:


gs_string


# In[ ]:


np.any([gs_string in list(d.keys()) for d in ab_counts])


# In[ ]:


from qiskit.visualization import plot_histogram
# plot_histogram(ab_counts[0], sort='value')

plot_histogram(dict(sorted(ab_counts[0].items(),key=lambda x: x[1])[-50:]), sort='value', target_string=max(ab_counts[0].items(),key=lambda x: x[1])[0])


# In[ ]:


bitstring_matrix_full,probs_arr_full = bit_prob_full[0]


# In[ ]:


import numpy as np
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion
from qiskit_addon_sqd.subsampling import postselect_and_subsample
import os
# configure jax to use 64 bit mode
import jax
jax.config.update("jax_enable_x64", True)

# tell JAX we are using CPU
jax.config.update('jax_platform_name', 'gpu')


rng = np.random.default_rng(12345)

# SQD options
iterations = 4

# Eigenstate solver options
n_batches = 5
samples_per_batch = 20000
max_davidson_cycles = 200

# Self-consistent configuration recovery loop
e_hist = np.zeros((iterations, n_batches))  # energy history
s_hist = np.zeros((iterations, n_batches))  # spin history
occupancy_hist = []
avg_occupancy = None
for i in range(iterations):
    print(f"Starting configuration recovery iteration {i}")
    # On the first iteration, we have no orbital occupancy information from the
    # solver, so we just post-select from the full bitstring set based on hamming weight.
    if avg_occupancy is None:
        bs_mat_tmp = bitstring_matrix_full
        probs_arr_tmp = probs_arr_full

    # If we have average orbital occupancy information, we use it to refine the full set of noisy configurations
    else:
        bs_mat_tmp, probs_arr_tmp = recover_configurations(
            bitstring_matrix_full,
            probs_arr_full,
            avg_occupancy,
            num_elec_a,
            num_elec_b,
            rand_seed=rng,
        )

    # Throw out configurations with incorrect particle number in either the spin-up or spin-down systems
    batches = postselect_and_subsample(
        bs_mat_tmp,
        probs_arr_tmp,
        hamming_right=num_elec_a,
        hamming_left=num_elec_b,
        samples_per_batch=samples_per_batch,
        num_batches=n_batches,
        rand_seed=rng,
    )

    # Run eigenstate solvers in a loop. This loop should be parallelized for larger problems.
    e_tmp = np.zeros(n_batches)
    s_tmp = np.zeros(n_batches)
    occs_tmp = []
    coeffs = []
    for j in range(n_batches):
        energy_sci, coeffs_sci, avg_occs, spin = solve_fermion(
            batches[j],
            hcore,
            eri,
            open_shell=open_shell,
            spin_sq=spin_sq,
            max_davidson=max_davidson_cycles,
        )
        energy_sci += nuclear_repulsion_energy
        e_tmp[j] = energy_sci
        s_tmp[j] = spin
        occs_tmp.append(avg_occs)
        coeffs.append(coeffs_sci)

    # Combine batch results
    avg_occupancy = np.mean(occs_tmp, axis=0)

    # Track optimization history
    e_hist[i, :] = e_tmp
    s_hist[i, :] = s_tmp
    occupancy_hist.append(avg_occupancy)


# In[ ]:


import matplotlib.pyplot as plt

# Data for energies plot
x1 = range(iterations)
e_diff = [abs(np.min(energies) - exact_energy) for energies in e_hist]
yt1 = [1.0, 1e-1, 1e-2, 1e-3, 1e-4]

# Chemical accuracy (+/- 1 milli-Hartree)
chem_accuracy = 0.001

# Data for avg spatial orbital occupancy
y2 = occupancy_hist[-1][0] + occupancy_hist[-1][1]
x2 = range(len(y2))

fig, axs = plt.subplots(1, 2, figsize=(12, 6))

# Plot energies
axs[0].plot(x1, e_diff, label="energy error", marker="o")
axs[0].set_xticks(x1)
axs[0].set_xticklabels(x1)
axs[0].set_yticks(yt1)
axs[0].set_yticklabels(yt1)
axs[0].set_yscale("log")
axs[0].set_ylim(1e-12,1e-1)
axs[0].axhline(y=chem_accuracy, color="#BF5700", linestyle="--", label="chemical accuracy (+/- 1 milli-Hartree)")
axs[0].set_title("Approximated Ground State Energy Error vs SQD Iterations")
axs[0].set_xlabel("Iteration Index", fontdict={"fontsize": 12})
axs[0].set_ylabel("Energy Error (Ha)", fontdict={"fontsize": 12})
axs[0].legend()

# Plot orbital occupancy
axs[1].bar(x2, y2, width=0.8)
axs[1].set_xticks(x2)
axs[1].set_xticklabels(x2)
axs[1].set_title("Avg Occupancy per Spatial Orbital")
axs[1].set_xlabel("Orbital Index", fontdict={"fontsize": 12})
axs[1].set_ylabel("Avg Occupancy", fontdict={"fontsize": 12})
plt.suptitle(f'All-to-All LO {backend.name}')
plt.tight_layout()
plt.savefig(f"all_to_all_LO_{system}_{basis}_CAS({sum(nelec)},{num_orbitals}).png",dpi=300,bbox_inches='tight')
plt.show()


# In[ ]:


pd.DataFrame([x1, e_diff],index=['Iteration','Energy Error (Ha)']).T.to_excel(f"all_to_all_LO_{system}_{basis}_CAS({sum(nelec)},{num_orbitals}).xlsx")


# In[ ]:





# In[ ]:


# df = pd.read_csv('../v2rdm_test/n2_psi4_cl_interface/sto3G_cas10_16/energies.csv')
df = pd.read_csv('../v2rdm_test/n2_psi4_cl_interface/631G_cas10_16/energies.csv')
LUCJ = pd.DataFrame.from_dict({"Method":"LUCJ (all-to-all; LO)","Energy":np.min(e_hist,axis=1)[-1]},orient='index').T
CASCI = pd.DataFrame.from_dict({"Method":"CASCI","Energy":exact_energy},orient='index').T


methods_df = pd.concat([df,LUCJ,CASCI])
methods_df.Method = [i.upper() for i in methods_df.Method]


# methods_df['Basis Set'] = len(methods_df)*['STO-3G']
methods_df['Basis Set'] = len(methods_df)*['6-31G']
methods_df['diff'] = (methods_df['Energy'] - methods_df.query("Method == 'FCI'")['Energy'].to_numpy())*1e3

methods_df.to_excel(f"methodscompared_all_to_all_LO_{system}_{basis}_CAS({sum(nelec)},{num_orbitals}).xlsx")


# In[ ]:


import seaborn as sns
sns.barplot(methods_df.query("Method !='FCI'"),hue='Method',x='Basis Set',y='diff')
plt.yscale('symlog')
plt.ylim(-10**2,10**3)
plt.ylabel("Deviation from FCI (mE$_{h}$)")
plt.hlines(0,-100,100,color='k',label='FCI')
plt.xlim(-0.5,0.5)
plt.hlines(1, -100, 100, color='r', label='Chemical Accuracy',linestyle='--')
plt.hlines(-1, -100, 100, color='r',linestyle='--')
plt.legend()
plt.xlabel('System')
plt.tight_layout()
# plt.savefig('N2_.png',dpi=300,bbox_inches='tight')
plt.show()


# In[ ]:




