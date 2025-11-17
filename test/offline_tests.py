import pandas as pd
import numpy as np
from generallucj import LUCJ
from qiskit_ibm_runtime import QiskitRuntimeService
import json
from qiskit_addon_sqd.counts import counts_to_arrays, bit_array_to_arrays


df = pd.read_csv("../experiments/GMJ_hchains.csv",index_col=None,header=None).rename(columns={0:"name",1:'basis',2:'layers',3:'distributed',4:'jobids'})

service = QiskitRuntimeService(channel='ibm_quantum_platform',instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::')


lucj_fcifile="./H2_STO-3G_L1_LUCJ_FCIDUMP"
lucj_counts="./H2_STO-3G_L1_LUCJ_ibm_quebec_counts.npz"
dlucj_fcifile="./H2_STO-3G_L1_dLUCJ_FCIDUMP"
dlucj_counts="./H2_STO-3G_L1_dLUCJ_ibm_quebec_counts.npz"

passed = []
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
                    instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::',
                    distributed=distributed, 
                    backend_name='ibm_quebec',                 
                    verbose=False)


    postprocess = [True, False]
    bitarraypath = [None, dlucj_counts, lucj_counts]
    fcidump_file = [None, dlucj_fcifile, lucj_fcifile]
    # print(f"Pattern: {pattern}")
    number_tests = len(postprocess)*len(bitarraypath)*len(fcidump_file)
    test = []
    for bit_value in bitarraypath:
        for fci_value in fcidump_file:
            for post in postprocess:
                # print(f"Distributed: {distributed}")
                # print(f"postprocess: {post}")
                # print(f"bitarraypath: {bit_value}")
                # print(f"fcidump_file: {fci_value}")
                out = initlucj(runjobs=False,postprocess=post,bitarraypath=bit_value,fcidump_file=fci_value)
                if post and (out is not None):
                    finalE = initlucj.nuclear_repulsion_energy + out[-1][-1].energy
                    if np.isclose(-1.13728399861044,finalE):
                        test.append(1)
                    else:
                        test.append(0)
                    
                else:
                    if out is None:
                        test.append(1)
                    else:
                        test.append(0)
    if sum(test)==number_tests:
        print("All passed")
        passed.append(True)
    else:
        print(f"{sum(test)} out of {number_tests} passed; debug")
        passed.append(False)
        
    print("Check user defined active space")
    initlucj = LUCJ(f"../experiments/molecules/hydrogen_chains/{name}.xyz", 
                    basis,
                    'c2v', 
                    n_froz = 0, 
                    active_space=None, 
                    n_electrons = 2, 
                    n_orbitals=2, 
                    spin_sq = 0, 
                    charge=0, 
                    pattern = pattern, 
                    layers = layers,
                    device = 'real',
                    shots = 10_000, 
                    optimization_level = 3, 
                    channel='ibm_quantum_platform',
                    instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::',
                    distributed=distributed, 
                    backend_name='ibm_quebec',                 
                    verbose=False)


    postprocess = [True, False]
    bitarraypath = [None, dlucj_counts, lucj_counts]
    fcidump_file = [None, dlucj_fcifile, lucj_fcifile]
    # print(f"Pattern: {pattern}")
    number_tests = len(postprocess)*len(bitarraypath)*len(fcidump_file)
    test = []
    for bit_value in bitarraypath:
        for fci_value in fcidump_file:
            for post in postprocess:
                # print(f"Distributed: {distributed}")
                # print(f"postprocess: {post}")
                # print(f"bitarraypath: {bit_value}")
                # print(f"fcidump_file: {fci_value}")
                out = initlucj(runjobs=False,postprocess=post,bitarraypath=bit_value,fcidump_file=fci_value)
                if post and (out is not None):
                    finalE = initlucj.nuclear_repulsion_energy + out[-1][-1].energy
                    if np.isclose(-1.13728399861044,finalE):
                        test.append(1)
                    else:
                        test.append(0)
                    
                else:
                    if out is None:
                        test.append(1)
                    else:
                        test.append(0)
                        
    if sum(test)==number_tests:
        print("All passed")
        passed.append(True)
    else:
        print(f"{sum(test)} out of {number_tests} passed; debug")
        passed.append(False)



    print("Check user defined active space (worst case)")
    initlucj = LUCJ(f"../experiments/molecules/hydrogen_chains/{name}.xyz", 
                    basis,
                    'c2v', 
                    n_froz = 0, 
                    active_space=range(0,2), 
                    n_electrons = 2, 
                    n_orbitals=2, 
                    spin_sq = 0, 
                    charge=0, 
                    pattern = pattern, 
                    layers = layers,
                    device = 'real',
                    shots = 10_000, 
                    optimization_level = 3, 
                    channel='ibm_quantum_platform',
                    instance='crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::',
                    distributed=distributed, 
                    backend_name='ibm_quebec',                 
                    verbose=False)


    postprocess = [True, False]
    bitarraypath = [None, dlucj_counts, lucj_counts]
    fcidump_file = [None, dlucj_fcifile, lucj_fcifile]
    # print(f"Pattern: {pattern}")
    number_tests = len(postprocess)*len(bitarraypath)*len(fcidump_file)
    test = []
    for bit_value in bitarraypath:
        for fci_value in fcidump_file:
            for post in postprocess:
                # print(f"Distributed: {distributed}")
                # print(f"postprocess: {post}")
                # print(f"bitarraypath: {bit_value}")
                # print(f"fcidump_file: {fci_value}")
                out = initlucj(runjobs=False,postprocess=post,bitarraypath=bit_value,fcidump_file=fci_value)
                if post and (out is not None):
                    finalE = initlucj.nuclear_repulsion_energy + out[-1][-1].energy
                    if np.isclose(-1.13728399861044,finalE):
                        test.append(1)
                    else:
                        test.append(0)
                    
                else:
                    if out is None:
                        test.append(1)
                    else:
                        test.append(0)
    if sum(test)==number_tests:
        print("All passed")
        passed.append(True)
    else:
        print(f"{sum(test)} out of {number_tests} passed; debug")
        passed.append(False)

print(np.all(passed))
