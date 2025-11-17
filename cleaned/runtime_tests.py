import pandas as pd
import numpy as np
from generallucj import LUCJ
from qiskit_ibm_runtime import QiskitRuntimeService
import json
from qiskit_addon_sqd.counts import counts_to_arrays, bit_array_to_arrays

df = pd.read_csv("../experiments/GMJ_hchains.csv",index_col=None,header=None).rename(columns={0:"name",1:'basis',2:'layers',3:'distributed',4:'jobids'})

test = []

for _, row in df.iloc[0:2].iterrows():
    rowdict = row.to_dict()
    name = str(rowdict['name'])
    basis = str(rowdict['basis'])
    layers = int(rowdict['layers'])
    distributed = bool(rowdict['distributed'])
    jobids = str(rowdict['jobids'])
    
    if distributed:
        pattern = 'alltoall'
    else:
        pattern = 'heavyhex'

    print("Check user defined active space range")
    initlucj = LUCJ(f"../experiments/molecules/hydrogen_chains/{name}.xyz", 
                    basis,
                    'c2v', 
                    n_froz = 0, 
                    active_space=range(0,2), 
                    n_electrons = None, 
                    n_orbitals=None, 
                    spin_sq = 0, 
                    charge=0, 
                    pattern = pattern, 
                    layers = layers,
                    device = 'real',
                    shots = 10_000, 
                    optimization_level = 3, 
                    channel='ibm_quantum_platform',
                    instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:cd4e7a04-6c0b-4615-83c5-42409b60319a::",
                    distributed=distributed, 
                    backend_name='default',                 
                    verbose=False)



    out = initlucj(runjobs=True,postprocess=True,bitarraypath=None,fcidump_file=None)
    if out is not None:
        finalE = initlucj.nuclear_repulsion_energy + out[-1][-1].energy
        if np.isclose(-1.13728399861044,finalE):
            test.append(1)
        else:
            test.append(0)
        
if sum(test)==2:
    print("All passed")
else:
    print(f"{sum(test)} out of 2 tests failed")