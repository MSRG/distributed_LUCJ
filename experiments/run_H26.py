from qiskit_addon_sqd.counts import counts_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion
from qiskit_addon_sqd.subsampling import postselect_and_subsample
from qiskit_ibm_runtime import RuntimeDecoder
from sql_methods import Write_SQL
from joblib import Parallel, delayed
import numpy as np
import json
import json
import jax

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
    
    if distributed:
        path = f'{path}/LO/raw'
    else:
        path = f'{path}/SingleQPU/raw'
    
    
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


def post_process(db_path, jobid, params):
    job_data, job_results, counts = get_job(db_path, jobid)
    if counts is None:
        print("Couldn't retrieve counts")
        return False

    # Check if distributed job and find relevant path
    distributed = job_data['distributed']
    
    # Get Post Processing Parameters from intial circuit compiliation
    if distributed:
        path = 'LO'
    else:
        path = 'SingleQPU'
    
    with open(f'./results/{path}/metadata/{jobid}_meta.json') as f:
        meta = json.load(f)
    
    num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
    num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
    hcore = np.array(meta['postprocessing_params']['hcore'])
    eri = np.array(meta['postprocessing_params']['eri'])
    open_shell = bool(meta['postprocessing_params']['open_shell'])
    spin_sq = int(meta['postprocessing_params']['spin_sq'])
    nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])
    
    # Extract counts within post_processing loop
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
    
    # energy (e) and spin (s) history
    e_hist = np.zeros((params['iterations'], params['batches']))
    s_hist = np.zeros((params['iterations'], params['batches']))
    occupancy_hist = []
    avg_occupancy = None
    for i in range(params['iterations']):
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
            samples_per_batch=params['samples'],
            num_batches=params['batches'],
            rand_seed=rng,)

        # Run eiegnstate solvers in a loop. This loop should be parallelized for larger problems.
        e_tmp = np.zeros(params['batches'])
        s_tmp = np.zeros(params['batches'])
        occs_tmp = []
        coeffs = []
        try:
            for j in range(params['batches']):
                print(f"Starting batch {i*params['batches'] + j+1} of {params['batches']*params['iterations']} for {job_data['molecule']} in {job_data['basis']} with {job_data['layers']} layers")
                energy_sci, coeffs_sci, avg_occs, spin = solve_fermion(
                    batches[j],
                    hcore,
                    eri,
                    open_shell=open_shell,
                    spin_sq=spin_sq,
                    max_davidson=params['davidson'],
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
            
        except Exception as e:
            raise Exception("Invalid results from noisy data. Try using more shots")
            
        finally:
            pass

    # Now we must save these results
    db = Write_SQL()
    db.connect(db_path)
    
    pid = db.writeresultprocessed(jobid, 
                                    params['iterations'],
                                    params['batches'], 
                                    params['samples'], 
                                    params['davidson'])
    
    db.rollback()
    db.disconnect()
    
    # Save final results
    with open(f'./results/{path}/results/{pid}_result.json', "w") as file:
        occupancy_hist = [o.tolist() for o in occupancy_hist]
        final_result = {'counts' : counts,
                    'e_hist' : e_hist.tolist(),
                    's_hist' : s_hist.tolist(),
                    'occupancy_hist' : occupancy_hist}
        
        json.dump(final_result, file)
    
    return pid


if __name__ == '__main__':
    writer = Write_SQL()
    writer.connect('jrm.db')

    cursor = writer.connection.cursor()
    cursor.execute("SELECT job FROM Job, MoleculeBasis WHERE mid=molecule and name = 'H26' and device='ibm_strasbourg' and layout='alltoall' and distributed=1;")
    res = cursor.fetchall()
    cursor.close()
    writer.disconnect()

    parameters =  {
        'iterations' : 5,   # Number of SQD iterations
        'batches' : 5,      # Number of batches
        'samples' : 20000,  # Number of samples per batch
        'davidson' : 200    # Maximum number of Davidson Cycles
    }

    n_cpus = 2

    out = Parallel(n_jobs=n_cpus)(delayed(post_process)('jrm.db', item[0], parameters) for item in res)