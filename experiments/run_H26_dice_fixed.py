import pyscf
import pyscf.cc
import pyscf.mcscf
import ffsim
import numpy as np
import matplotlib.pyplot as plt

from qiskit import QuantumCircuit, QuantumRegister
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

from qiskit_ibm_runtime import QiskitRuntimeService
from qiskit_ibm_runtime import SamplerV2 as Sampler
from qiskit_addon_sqd.counts import counts_to_arrays

from sql_methods import Write_SQL
import json
import pickle 

import numpy as np
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_dice_solver import solve_fermion
from qiskit_addon_sqd.subsampling import postselect_and_subsample
import os
import jax

writer = Write_SQL()
writer.connect('jrm_diatomics.db')
res = [item[0] for item in writer.raw_sql_query("SELECT job FROM Job, MoleculeBasis WHERE mid=molecule and name = 'H26' and device='ibm_strasbourg' and layout='alltoall' and distributed=1;")]
writer.disconnect()

# SQD options
iterations = 5

# Eigenstate solver options
n_batches = 5
samples_per_batch = 20000
max_davidson_cycles = 200

for job in res[:1]:
    with open(f'results/metadata/{job}_meta.json', 'r') as f:
        params = json.load(f)
        processing_params = params['postprocessing_params']

        num_elec_a = processing_params['num_elec_a']
        num_elec_b = processing_params['num_elec_b']
        n_electrons = num_elec_a + num_elec_b
        hcore = processing_params['hcore']
        eri = processing_params['eri']
        nuclear_repulsion_energy = processing_params['nuclear_repulsion_energy']
        open_shell = processing_params['open_shell']
        spin_sq = processing_params['spin_sq']
        try:
            num_orbitals = processing_params['num_orbitals']
        except Exception as e:
            print(e)
            writer.connect('jrm_diatomics.db')
            tmp = writer.raw_sql_query(f"SELECT active_space_upper, active_space_lower FROM Job WHERE job='{job}';", 1)
            num_orbitals = int(tmp[0]) - int(tmp[1])

    with open(f'results/counts/{job}_counts.pkl', 'rb') as f:
        counts = pickle.load(f)

    # Assuming distributed is true
    coefficients = params['circuit_params']['coefficients']
    counts_compiled = {}
    for i, coeff in enumerate(coefficients):
        for key, value in counts[i].items():
            if key in counts_compiled.keys():
                counts_compiled[key] += coeff*value
            else:
                counts_compiled[key] = coeff*value

    bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts_compiled)

    # Convert counts into bitstring and probability arrays
    # bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)

    from qiskit.visualization import plot_histogram
    plot_histogram(dict(sorted(counts.items(),key=lambda x: x[1])[-50:]), sort='value', target_string=max(counts.items(),key=lambda x: x[1])[0])

    jax.config.update("jax_enable_x64", True)

    # tell JAX we are using CPU
    jax.config.update('jax_platform_name', 'gpu')

    mpirun_opts = ["-quiet", "-n", "2"]

    rng = np.random.default_rng(12345)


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
            energy_sci, coeffs_sci, avg_occs = solve_fermion(
                batches[j],
                hcore,
                eri,
                open_shell=open_shell,
                mpirun_options=mpirun_opts,
                temp_dir='~/'
            )
            energy_sci += nuclear_repulsion_energy
            e_tmp[j] = energy_sci
            # s_tmp[j] = spin
            occs_tmp.append(avg_occs)
            coeffs.append(coeffs_sci)

        avg_occupancy = np.mean(occs_tmp, axis=0)
        
        # Track optimization history
        e_hist[i, :] = e_tmp
        # s_hist[i, :] = s_tmp
        occupancy_hist.append(avg_occupancy)

    final_result = {'counts' : counts,
            'e_hist' : e_hist.tolist(),
            'occupancy_hist' : occupancy_hist}

    writer.connect('jrm_diatomics.db')
    pid = writer.writeresultprocessed(job, 
                                    iterations,
                                    n_batches, 
                                    samples_per_batch, 
                                    None)
    print(pid)
    # Save final results
    with open(f'./results/results/{pid}_result.json', "w") as file:
        json.dump(final_result, file)
    writer.commit()
    writer.disconnect()
