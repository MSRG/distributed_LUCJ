#!/usr/bin/env python
# coding: utf-8

# In[1]:


# Imports and initializes the ExperimentManager for different databases
import pandas as pd
import numpy as np
import json
from glob import glob
from helper_functions import ExperimentManager, ExperimentVisualizer
import os
import seaborn as sns
import matplotlib.pyplot as plt
from itertools import product
from itertools import combinations
# Select the database to use. This will be created if it does not exist.
# db_file = 'example.db'
# db= 'jrm2_all.db'
# db = 'jrm_diatomics.db'
# db = 'gmj_nacenes.db'
db = 'gmj_fixed.db'
# Intialize ExperimentManager from database file. This will be populated if it
# is a new database.
# handler = ExperimentManager(db_file, backend_name=r'ibm_strasbourg')
# handler_akr = ExperimentManager(db_akr, backend_name=r'ibm_strasbourg')
handler = ExperimentManager(db, backend_name=r'ibm_quebec',channel='ibm_quantum_platform',instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::')
# handler_gmj = ExperimentManager(db_akr, backend_name=r'ibm_strasbourg')

print(handler)


# In[2]:


master = handler.master_df()
master = master[master['device']=='ibm_quebec']
moldf = handler.molecule_df()

diatomicdf = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0).reset_index(drop=True)
diatomickey = moldf[moldf['name'].isin([os.path.basename(i).replace('.xyz','') for i in diatomicdf['structure']])]

masterdiatomic = master[master['molecule'].isin(diatomickey.index)]


# In[3]:


parameters =  {
    'iterations' : 10,   # Number of SQD iterations
    'batches' : 5,      # Number of batches
    'samples' : 20000,  # Number of samples per batch
    'davidson' : 200    # Maximum number of Davidson Cycles
}


# In[34]:


masterdiatomic[masterdiatomic['job']=='d3vsia4v6o9s73cv6pjg']


# In[35]:


masterdiatomic[masterdiatomic['job']=='d3vsia6jbaoc73cqi0j0']


# In[ ]:





# In[5]:


saved = []

for mid, name, basis in diatomickey.reset_index()[['mid', 'name', 'basis']].values:
    for layers, distributed in product([1], [0, 1]):
        founddf = masterdiatomic[
            (masterdiatomic['molecule'] == mid)
            & (masterdiatomic['layers'] == layers)
            & (masterdiatomic['distributed'] == distributed)
        ]

        if founddf.empty:
            # search in all local databases
            found = False
            for database in glob("*db"):
                handler = ExperimentManager(
                    database,
                    backend_name='ibm_quebec',
                    channel='ibm_quantum_platform',
                    instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::'
                )
                searchdf = handler.master_df()
                if isinstance(searchdf, bool):
                    continue

                searchdf = searchdf[
                    (searchdf['molecule'] == mid)
                    & (searchdf['layers'] == layers)
                    & (searchdf['distributed'] == distributed)
                ]
                if not searchdf.empty:
                    saved.append((mid, name, basis, layers, distributed, database, searchdf['job'].unique()))
                    found = True
                    break  # stop after first match to avoid duplicates
            if not found:
                print(f"No job found for {mid=}, {layers=}, {distributed=}")
        else:
            # already in masterdiatomic, append once
            saved.append((mid, name, basis, layers, distributed, db, founddf['job'].unique()))


# In[6]:


savedDF = pd.DataFrame(saved,columns=['mid','name','basis','layers','distributed','db','job'])
savedDF['job'] = [i[0] for i in savedDF['job'].values]

for job in savedDF['job']:
    print(os.path.exists(f'./results/metadata/{jobid}_meta.json'))


# In[64]:


for _ , row in diatomicdf.iterrows():
    rowdict = row.to_dict()
    structure=rowdict['structure']
    basis=rowdict['basis']
    sym=rowdict['sym']
    spin_sq=rowdict['spin_sq']
    charge=rowdict['charge']
    n_froz=rowdict['n_froz']
    active_space=rowdict['active_space']
    print(type(eval(active_space)))


# In[67]:





# In[ ]:


def post_process(jobid, params, num_jobs=1):


    job_query = self.get_job(jobid)
    if job_query is False:
        print('Job Not Found')
        return False
    job_data, job_results, counts = job_query


    if counts is None:
        print("Couldn't retrieve counts")
        return False

    # Check if distributed job and find relevant path
    distributed = job_data['distributed']

    # try:
    # Get Post Processing Parameters from intial circuit compiliation
    with open(f'./results/metadata/{jobid}_meta.json') as f:
        meta = json.load(f)
    # except:
    #     import subprocess
    #     cmd=["scp", f"grierjones@134.128.192.185:/home/grierjones/distributed_LUCJ/experiments/results/metadata/{jobid}_meta.json", f'./results/metadata/{jobid}_meta.json']
    #     subprocess.run(cmd, check=True)
    #     # Get Post Processing Parameters from intial circuit compiliation
    #     with open(f'./results/metadata/{jobid}_meta.json') as f:
    #         meta = json.load(f)            


    num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
    num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
    hcore = np.array(meta['postprocessing_params']['hcore'])
    num_orbitals = hcore.shape[0]
    eri = np.array(meta['postprocessing_params']['eri'])
    open_shell = bool(meta['postprocessing_params']['open_shell'])
    spin_sq = int(meta['postprocessing_params']['spin_sq'])
    nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])

    # Extract counts within post_processing loop
    if distributed:
        coefficients = meta['circuit_params']['coefficients']
        counts_compiled = {}
        for i, coeff in enumerate(coefficients):
            for key, value in counts[i].items():
                if key in counts_compiled.keys():
                    counts_compiled[key] += coeff*value
                else:
                    counts_compiled[key] = coeff*value
        # bit_prob_full = []
        # for i in counts:
        #     bit_prob_full.append(counts_to_arrays(i))
        # bitstring_matrix_full,probs_arr_full = bit_prob_full[0]

        bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts_compiled)
    else:
        bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)

    rng = np.random.default_rng(12345)
    jax.config.update("jax_enable_x64", True)

    # tell JAX we are using CPU
    jax.config.update('jax_platform_name', 'gpu')
    # configure jax to use 64 bit mode        
    # SQD options
    energy_tol = 1e-3
    occupancies_tol = 1e-3

    # Eigenstate solver options
    # TODO: Double check this
    symmetrize_spin = not open_shell
    carryover_threshold = 1e-4

    # Pass options to the built-in eigensolver. If you just want to use the defaults,
    # you can omit this step, in which case you would not specify the sci_solver argument
    # in the call to diagonalize_fermionic_hamiltonian below.
    # TODO: Make sure mpi_opts are fine
    sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)

    # List to capture intermediate results
    result_history = []
    def listify(item):
        if item is None: 
            return None
        else: 
            return item.tolist()

    def callback(results: list[SCIResult]):
        result_history.append([{'energy': res.energy, 
                                'sci_state': {
                                    'amplitudes': res.sci_state.amplitudes.tolist(),
                                    'ci_strs_a': res.sci_state.ci_strs_a.tolist(),
                                    'ci_strs_b': res.sci_state.ci_strs_b.tolist(),
                                    'norb': res.sci_state.norb,
                                    'nelec': res.sci_state.nelec}, 
                            'orbital_occupancies': (res.orbital_occupancies[0].tolist(), res.orbital_occupancies[1].tolist()), 
                            'rdm1': listify(res.rdm1), 'rdm2': listify(res.rdm2)} for res in results])
        iteration = len(result_history)
        print(f"Iteration {iteration}")
        for i, result in enumerate(results):
            print(f"\tSubsample {i}")
            print(f"\t\tEnergy: {result.energy + nuclear_repulsion_energy}")
            print(
                f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}"
            )

    bit_array = BitArray.from_bool_array(bitstring_matrix_full)

    result = diagonalize_fermionic_hamiltonian(
        hcore,
        eri,
        bit_array,
        samples_per_batch=params['samples'],
        norb=num_orbitals,
        nelec=(num_elec_a, num_elec_b), 
        num_batches=params['batches'],
        energy_tol=energy_tol,
        occupancies_tol=occupancies_tol,
        max_iterations=params['iterations'],
        sci_solver=sci_solver,
        symmetrize_spin=symmetrize_spin,
        carryover_threshold=carryover_threshold,
        callback=callback,
        seed=12345,
    )

    subspace_dimension = 0
    for item in result_history:
        for i, res in enumerate(item):
            temp_dimn = np.prod(np.array(res['sci_state']['amplitudes']).shape)
            if temp_dimn > subspace_dimension:
                subspace_dimension = temp_dimn


    # Now we must save these results
    db = Write_SQL()
    db.connect(self.db_path)

    pid = db.writeresultprocessed(jobid, 
                                  params['iterations'],
                                  params['batches'], 
                                  params['samples'], 
                                  params['davidson'],
                                  subspace_dimension)

    db.commit()
    db.disconnect()

    # Save final results
    try:
        with open(f'./results/results/{pid}_result.json', "w") as file:
            final_result = {'counts' : counts,
                    'results': result_history}

            json.dump(final_result, file)
    except Exception as e:
        print(f"ERROR WRITING TO JSON FILE: {e}")
        print("Returning pid, counts, results")
        return False
        return pid, counts, result
    return pid


# In[47]:


from qiskit_ibm_runtime import QiskitRuntimeService

service = QiskitRuntimeService(
    channel='ibm_quantum_platform',
    instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:887437c2-b2f6-4d10-9b6f-619ed19e7315::'
)
job = service.job('d3b4glfc8jls73currug')
job_result = job.result()

# To get counts for a particular pub result, use
#
# pub_result = job_result[<idx>].data.<classical register>.get_counts()
#
# where <idx> is the index of the pub and <classical register> is the name of the classical register.
# You can use circuit.cregs to find the name of the classical registers.


# In[51]:


service.jobs(session_id=job.session_id)


# In[11]:


parameters =  {
    'iterations' : 10,   # Number of SQD iterations
    'batches' : 5,      # Number of batches
    'samples' : 20000,  # Number of samples per batch
    'davidson' : 200    # Maximum number of Davidson Cycles
}



# In[31]:


masterdiatomic[masterdiatomic.job.isin(savedDF[savedDF['distributed']==1].job)]


# In[32]:


import subprocess
for job in savedDF[savedDF['distributed']==0].job:
    local_file=f'./results/metadata/{job}_meta.json'
    if os.path.exists(local_file) == False:
        try: 
            cmd = ["scp", f"grierjones@134.128.192.185:/home/grierjones/distributed_LUCJ/experiments/results/metadata/{job}_meta.json", local_file]
            subprocess.run(cmd, check=True)
        except subprocess.CalledProcessError:
            print(job)


# In[ ]:


dfrerun


# In[ ]:


newdfs


# In[ ]:


dfdia = pd.read_excel('gmj_version_diatomics_results_shot_scaling.xlsx',index_col=0)
dfdiaog = pd.read_excel('diatomics_results_shot_scaling.xlsx',index_col=0)


# In[ ]:


refE = pd.read_excel("diatomic_CASCI_Energies.xlsx",index_col=0)


# In[ ]:




