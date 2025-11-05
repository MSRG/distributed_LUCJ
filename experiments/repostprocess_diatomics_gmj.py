#!/usr/bin/env python
# coding: utf-8

# In[ ]:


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


# In[ ]:


master = handler.master_df()
master = master[master['device']=='ibm_quebec']
moldf = handler.molecule_df()

diatomicdf = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0).reset_index(drop=True)
diatomickey = moldf[moldf['name'].isin([os.path.basename(i).replace('.xyz','') for i in diatomicdf['structure']])]

masterdiatomic = master[master['molecule'].isin(diatomickey.index)]


# In[ ]:


parameters =  {
    'iterations' : 10,   # Number of SQD iterations
    'batches' : 5,      # Number of batches
    'samples' : 20000,  # Number of samples per batch
    'davidson' : 200    # Maximum number of Davidson Cycles
}


# In[ ]:





# In[ ]:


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


# In[ ]:


# from qiskit_ibm_runtime import QiskitRuntimeService

# service = QiskitRuntimeService(
#     channel='ibm_quantum_platform',
#     instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:887437c2-b2f6-4d10-9b6f-619ed19e7315::'
# )
# job = service.job('d3b4glfc8jls73currug')
# job_result = job.result()
# [i.job_id() for i in service.jobs(session_id=job.session_id)]


# In[ ]:


savedDF = pd.DataFrame(saved,columns=['mid','name','basis','layers','distributed','db','job'])
savedDF['job'] = [i[0] for i in savedDF['job'].values]


# In[ ]:


for _, row in savedDF.iterrows():
    row_dict = row.to_dict()
    mid = row_dict['mid']
    name = row_dict['name']
    basis = row_dict['basis']
    layers = row_dict['layers']
    distributed = row_dict['distributed']
    job = row_dict['job']
    local = f'./results/metadata/{job}_meta.json'
    if os.path.exists(local)==False:
        if bool(distributed):
            handler.spoof_meta(name, basis, job, layers=1, shots=1000, distributed=distributed, optimization_level=3, pattern='alltoall',device="real")
        else:
            handler.spoof_meta(name, basis, job, layers=1, shots=1000, distributed=distributed, optimization_level=3, pattern='heavyhex',device="real")


# In[ ]:


# To get counts for a particular pub result, use
#
# pub_result = job_result[<idx>].data.<classical register>.get_counts()
#
# where <idx> is the index of the pub and <classical register> is the name of the classical register.
# You can use circuit.cregs to find the name of the classical registers.


# In[ ]:


parameters =  {
    'iterations' : 10,   # Number of SQD iterations
    'batches' : 5,      # Number of batches
    'samples' : 20000,  # Number of samples per batch
    'davidson' : 200    # Maximum number of Davidson Cycles
}



# In[ ]:


#['results']


# In[ ]:


postprocessed = []
for _, row in savedDF.iterrows():
    row_dict = row.to_dict()
    mid = row_dict['mid']
    name = row_dict['name']
    basis = row_dict['basis']
    layers = row_dict['layers']
    distributed = row_dict['distributed']
    job = row_dict['job']
    pid = handler.post_process(job,parameters)
    with open(f'./results/metadata/{jobid}_meta.json') as f:
        meta = json.load(f)    
        
    nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])        
    with open(f'./results/results/{pid}_result.json', "r") as file:
        finalE = json.load(file)['results'][-1][-1]['energy']
        postprocessed.append((name, basis, layers, finalE))


# In[ ]:


dfdia = pd.read_excel('gmj_version_diatomics_results_shot_scaling.xlsx',index_col=0)
dfdiaog = pd.read_excel('diatomics_results_shot_scaling.xlsx',index_col=0)


# In[ ]:


pd.DataFrame(postprocessed,columns=dfdia.columns).to_excel('gmj_version_diatomics_results_shot_scaling_repost.xlsx')


# In[ ]:


refE = pd.read_excel("diatomic_CASCI_Energies.xlsx",index_col=0)


# In[ ]:




