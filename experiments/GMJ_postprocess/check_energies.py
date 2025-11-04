#!/usr/bin/env python
# coding: utf-8
import pandas as pd
import numpy as np
import json
from glob import glob
from helper_functions import ExperimentManager, ExperimentVisualizer
import os
import seaborn as sns
import matplotlib.pyplot as plt
from itertools import product
from shutil import copy

basis = ["STO-3G",'cc-pVDZ','cc-pVTZ']
hchains = pd.read_csv("GMJ_hchains.csv",header=None).rename(columns={0:"molecule",1:"basis",2:"layers",3:"distributed",4:"jobid"})

undecadf = pd.read_csv("GMJ_undecacene.csv")
dodecacene = pd.read_csv("GMJ_dodecacene.csv")

stackeddf = pd.concat([hchains,undecadf,dodecacene]).astype({"distributed":int})

# In[2]:


db = 'gmj_combined_database.db'
# Intialize ExperimentManager from database file. This will be populated if it
# is a new database.
handler = ExperimentManager(db, backend_name=r'ibm_quebec',channel='ibm_quantum_platform',instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::')

print(handler)

masterdf = handler.master_df()
for idx, row in stackeddf.iterrows():
    rowdict = row.to_dict()
    molecule = rowdict['molecule']
    basis = rowdict['basis']
    layers = rowdict['layers']
    distributed = rowdict['distributed']
    jobid = rowdict['jobid']
    pid = masterdf.loc[masterdf['job']==jobid,:].index
    with open(f'./results/results/{pid}_result.json', "r") as file:
        results = json.load(file)
    
    print(molecule, basis, layers, distributed, results['results']['energy'])
