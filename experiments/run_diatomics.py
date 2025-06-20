from qiskit_addon_sqd.counts import counts_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion
from qiskit_addon_sqd.subsampling import postselect_and_subsample
from qiskit_ibm_runtime import RuntimeDecoder, QiskitRuntimeService
from sql_methods import Write_SQL
from joblib import Parallel, delayed
import numpy as np
import json
import json
import jax
import time
import logging
import os

def get_job(db_path, jobid):
    db = Write_SQL()
    db.connect(db_path)
    
    job_data = db.getjobinfo(jobid)
    
    # path = os.getcwd()
    path = './results'
    
    # Check if query was executed successfully
    if isinstance(job_data, bool):
        print('Job does not exist')
        db.disconnect()
        return False
    job_data = job_data
    # print(job_data)
    
    # Check if distributed job and find relevant path
    distributed = job_data['distributed']
    
    path = f'{path}/raw'
    
    
    # Check if the raw results of the job have been saved. If not, save
    # them, otherwise, load them. Perform SQL query to get job meta data
    # and any existing post processed results.
    
    try:
        if distributed:
            jobid = {0 : job_data['job0'],
                        1 : job_data['job1']}
            
            with open(f'{path}/{jobid[0]}_raw.json', "r") as file:
                result0 = json.load(file, cls=RuntimeDecoder)
                
            with open(f'{path}/{jobid[1]}_raw.json', "r") as file:
                result1 = json.load(file, cls=RuntimeDecoder)
                
            job_results = {0 : result0,
                            1 : result1}
        
        else:
            with open(f'{path}/{jobid}_raw.json', "r") as file:
                job_results = json.load(file, cls=RuntimeDecoder)
                
    except Exception as e:
        print(e)
        db.disconnect()
        return False
    
    if job_results is not None:
        if distributed:
            a_res = job_results[0]
            b_res = job_results[1]
        
            counts = []
            for a,b in zip(a_res, b_res):
                a_count = a.data['observable_measurements'].get_counts()
                b_count = b.data['observable_measurements'].get_counts()

                ab_count = {bk+ak:(av+bv)//2 for (ak,av),(bk,bv) \
                            in zip(a_count.items(),b_count.items())}
                counts.append(ab_count)
        else:
            pub_result = job_results[0]
            counts = pub_result.data.meas.get_counts()
    else: counts = None
    
    db.disconnect()
    return job_data, job_results, counts


def _batch_helper(hcore, eri, open_shell, spin_sq, nuclear_repulsion_energy, batches, max_davidson_cycles, j):
    energy_sci, coeffs_sci, avg_occs, spin = solve_fermion(
        batches[j],
        hcore,
        eri,
        open_shell=open_shell,
        spin_sq=spin_sq,
        max_davidson=max_davidson_cycles,
    )
    energy_sci += nuclear_repulsion_energy

    return energy_sci, spin, avg_occs, coeffs_sci

def post_process(db_path, jobid, num_jobs=1, iterations=10, n_batches=5, max_davidson_cycles = 200,  samples_per_batch=20000):
    job_data, job_results, counts = get_job(db_path, jobid)
    if counts is None:
        print("Couldn't retrieve counts")
        return False

    # Check if distributed job and find relevant path
    distributed = job_data['distributed']
    
    # Get Post Processing Parameters from intial circuit compiliation

    
    with open(f'./results/metadata/{jobid}_meta.json') as f:
        meta = json.load(f)
    
    num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
    num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
    hcore = np.array(meta['postprocessing_params']['hcore'])
    eri = np.array(meta['postprocessing_params']['eri'])
    open_shell = bool(meta['postprocessing_params']['open_shell'])
    spin_sq = int(meta['postprocessing_params']['spin_sq'])
    nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])

    if distributed:
        bit_prob_full = []
        for i in counts:
            bit_prob_full.append(counts_to_arrays(i))
        bitstring_matrix_full,probs_arr_full = bit_prob_full[0]
    else:
        bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)
    
    rng = np.random.default_rng(12345)
    jax.config.update("jax_enable_x64", True)
    
    # tell JAX we are using CPU
    jax.config.update('jax_platform_name', 'gpu')
    # configure jax to use 64 bit mode        
    # Self-consistent configuration recovery loop
    e_hist = np.zeros((iterations, n_batches))  # energy history
    s_hist = np.zeros((iterations, n_batches))  # spin history
    occupancy_hist = []
    avg_occupancy = None
    for i in range(iterations):
        # print(f"Starting configuration recovery iteration {i}")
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

        # Run eiegnstate solvers in a loop. This loop should be parallelized for larger problems.
        try:
            out = Parallel(n_jobs=num_jobs)(delayed(_batch_helper)(hcore, eri, open_shell, spin_sq, nuclear_repulsion_energy, batches, max_davidson_cycles, j) for j in range(n_batches))
            e_tmp, s_tmp, occs_tmp, coeffs = zip(*out)

            del coeffs

            # Combine batch results
            avg_occupancy = np.mean(occs_tmp, axis=0)
        
            # Track optimization history
            e_hist[i, :] = e_tmp
            s_hist[i, :] = s_tmp
            occupancy_hist.append(avg_occupancy)
        except Exception as e:
            print(e)
            print("Invalid results from noisy data. Try using more shots")
            final_result = None
            return jobid, iterations, n_batches, samples_per_batch, max_davidson_cycles, final_result
        finally:
            pass    
    
    occupancy_hist = [[tuple([o.tolist() for o in oc]) for oc in occ] for occ in occupancy_hist]
    if type(e_hist) != list:
        e_hist = e_hist.tolist()
    if type(s_hist) != list:
        s_hist = s_hist.tolist()
    final_result = {'counts' : counts,
                'e_hist' : e_hist,
                's_hist' : s_hist,
                'occupancy_hist' : occupancy_hist}
    
    print(f"{jobid} run")

    return jobid, iterations, n_batches, samples_per_batch, max_davidson_cycles, final_result


if __name__ == '__main__':
    logging.basicConfig(filename='runtime.log', level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
    start_time = time.time()

    f = open("API_key.txt")
    token = f.read()

    QiskitRuntimeService.save_account(channel='ibm_quantum', instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac', token=token, overwrite=True)

    writer = Write_SQL()
    writer.connect('jrm2_copy.db')

    cursor = writer.connection.cursor()
    cursor.execute("SELECT job.job FROM (Job FULL JOIN ProcessedResult ON job.job=processedresult.job) jp, MoleculeBasis, Molecule WHERE pid IS NULL and molecule.name=moleculebasis.name and file='updated_diatomics_parameters.xlsx' and mid=molecule and device='ibm_strasbourg' and layout='alltoall' and distributed=1;")
    res = cursor.fetchall()
    cursor.close()
    writer.disconnect()

    real_runs = []
    for item in res:
        if os.path.exists(f'results/metadata/{item[0]}_meta.json'):
            real_runs.append(item)

    parameters =  {
        'iterations' : 5,   # Number of SQD iterations
        'batches' : 5,      # Number of batches
        'samples' : 20000,  # Number of samples per batch
        'davidson' : 200    # Maximum number of Davidson Cycles
    }

    out = Parallel(n_jobs=5)(delayed(post_process)('jrm2_copy.db', item[0], num_jobs=5, iterations=10, n_batches=5) for item in real_runs)

    db = Write_SQL()
    db.connect('jrm2_copy.db')
    
    skipped = []
    pids = []
    for jobid, iterations, n_batches, samples_per_batch, max_davidson_cycles, final_result in out:
        if final_result is None:
            print(f"Skipped job {jobid}")
            skipped.append(jobid)
        else:            
            pid = db.writeresultprocessed(jobid, 
                                            iterations,
                                            n_batches, 
                                            samples_per_batch, 
                                            max_davidson_cycles)
            pids.append(pid)
            # Save final results
            with open(f'./results/results/{pid}_result.json', "w") as file:
                json.dump(final_result, file)
    db.commit()
    db.disconnect()

    print("PIDS:")
    for item in pids:
        print(item)
    print("Skipped jobs:")
    for item in skipped:
        print(item)

    end_time = time.time()
    elapsed_time = end_time - start_time
    print(f"Time to run: {elapsed_time}")
    logging.info(f'Script runtime: {elapsed_time:.4f} seconds')
