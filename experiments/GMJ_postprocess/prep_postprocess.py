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
from shutil import copy
from tqdm.notebook import tqdm
chains = sorted([os.path.basename(i).replace('.xyz','') for i in glob("../distributed_LUCJ/experiments/molecules/hydrogen_chains/*xyz")],key=lambda x: int(x.strip('H')))
basis = ["STO-3G",'cc-pVDZ','cc-pVTZ']
hchains = pd.read_csv("GMJ_hchains.csv",header=None).rename(columns={0:"molecule",1:"basis",2:"layers",3:"distributed",4:"jobid"})

undecadf = pd.read_csv("GMJ_undecacene.csv")
dodecacene = pd.read_csv("GMJ_dodecacene.csv")


# In[2]:


db = 'gmj_combined_database.db'
# Intialize ExperimentManager from database file. This will be populated if it
# is a new database.
handler = ExperimentManager(db, backend_name=r'ibm_quebec',channel='ibm_quantum_platform',instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::')


# In[3]:


stackeddf = pd.concat([hchains,undecadf,dodecacene]).astype({"distributed":int})


# In[6]:


masterdf = handler.master_df()


# In[ ]:


def createrun(molecule, basis, layers, distributed, jobid):
    filecontents=f"""# Imports and initializes the ExperimentManager for different databases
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

db = 'gmj_combined_database.db'
# Intialize ExperimentManager from database file. This will be populated if it
# is a new database.
handler = ExperimentManager(db, backend_name=r'ibm_quebec',channel='ibm_quantum_platform',instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::')

print(handler)


parameters =  {{
    'iterations' : 10,   # Number of SQD iterations
    'batches' : 5,      # Number of batches
    'samples' : 20000,  # Number of samples per batch
    'davidson' : 200    # Maximum number of Davidson Cycles
}}

handler.post_process_dice("{jobid}", parameters,mpiprocess=64,temp_dir='./',clean_temp_dir=True)
"""    
    with open(f"{molecule}_{basis}_L{layers}_d{distributed}.py",'w') as f:
        f.write(filecontents)


    runfile=f"""#!/bin/bash
#SBATCH --time=0-8:00:00
#SBATCH -J {molecule}_{basis}_L{layers}_d{distributed}
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --mem-per-cpu=1000M
#SBATCH --error={molecule}_{basis}_L{layers}_d{distributed}.e%J
#SBATCH --output={molecule}_{basis}_L{layers}_d{distributed}.o%j



echo 'About to run python file'
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
module load openblas
source /lustre09/project/6004825/gjones/ENV/bin/activate
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
echo "Running in directory: $(pwd)"
python {molecule}_{basis}_L{layers}_d{distributed}.py 
echo "File run"    
"""
    with open(f"{molecule}_{basis}_L{layers}_d{distributed}.sh",'w') as f:
            f.write(runfile)


# In[ ]:


for idx, row in stackeddf.iterrows():
    rowdict = row.to_dict()
    molecule = rowdict['molecule']
    basis = rowdict['basis']
    layers = rowdict['layers']
    distributed = rowdict['distributed']
    jobid = rowdict['jobid']
    createrun(molecule, basis, layers, distributed, jobid)
    # copy(f"../results/metadata/{jobid}_meta.json",f'./results/metadata/{jobid}_meta.json')


# - [ ] undecacene (biggest that fits one device)
#     - dloLUCJ and LUCJ
# 	- [ ] L=1,3,5
# 	- [ ] STO-3G
# - [ ] dodecacene
#     - Shot scaling (same original shots as undecacene)
#     - ONLY dloLUCJ
#     - [ ] L=1,3,5
# 	- [ ] STO-3G
# - [ ] Rerun missing diatomics

# In[ ]:




