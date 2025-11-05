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
                print(database)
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
    meta=f'./results/metadata/{job}_meta.json'
    print(meta,os.path.exists(meta))

