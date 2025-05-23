#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 23 15:41:53 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""
import os
import json
import matplotlib.pyplot as plt
import numpy as np
from itertools import combinations
import pandas as pd
import networkx as nx
import sys
# !{sys.executable} -m pip install networkx
import pyscf
import pyscf.cc
import pyscf.mcscf
from pyscf.tools import molden
import ffsim


import datetime
from qiskit import QuantumCircuit, transpile, QuantumRegister
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.primitives import StatevectorSampler
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit.transpiler import CouplingMap
from qiskit.visualization import plot_circuit_layout, plot_coupling_map, plot_histogram

from qiskit_aer import AerSimulator

from qiskit_addon_sqd.counts import counts_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion
from qiskit_addon_sqd.subsampling import postselect_and_subsample

from qiskit_ibm_runtime.fake_provider import FakeQuebec
from qiskit_ibm_runtime import QiskitRuntimeService
from qiskit_ibm_runtime import SamplerV2 as Sampler

from itertools import product

from generallucj import LUCJ

def moleculejob(molecule, basis, path, symmetry, n_froz, active_space, spin_sq, charge, device, distributed, shots, layers):
    job = []
    
    for shot, layer in product(shots, layers):
        qc = LUCJ(path,
            basis,
            symmetry,
            n_froz,
            active_space = active_space,
            device=device,
            shots=shot,
            spin_sq=spin_sq,
            open_shell=(spin_sq!=0),
            charge=charge,
            distributed=distributed,
            layers=layer,
            instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac')
        tempjob = {'qc': qc, 'molecule': molecule, 'basis': basis, 'shots': shots, 'layers': layers}
        setup = qc.setupjob()
        if type(setup) == dict:
            tempjob['job'] = {key: value.job_id() for key, value in setup.items()}
        else:
            tempjob['job'] = setup.job_id()
        job.append(tempjob)

    return job

def sendjobs(read, device='statevector', distributed=False, shots=[10], layers=[1], entries=None):
    df = pd.read_excel(read, sheet_name='Sheet1')
    
    if entries == None:
        entries = range(df.shape[0])
    jobs = []
    j = 1
    
            
    # TODO: rename n-accnes if excel file different name
    jobmetapath = { 
                'h2n_parameters.xlsx' : 'hydrogen-chains',
                'updated_diatomics_parameters.xlsx' : 'diatomics',
                'n-accness_parameters.xlsx' : 'n-accnes',
                'misc_parameters.xlsx' : 'misc'}

    df_meta = pd.DataFrame(columns=['jobid', 'backend', 'basis', 'layers', 'shots'])
    
    for i in entries:
        basis = df.at[i, 'basis']
        path = df.at[i, 'structure']
        symmetry = df.at[i, 'sym']
        n_froz = df.at[i, 'n_froz']
        spin_sq = df.at[i, 'spin_sq']
        charge = df.at[i, 'charge']

        start = path.find('/', path.find('molecules/') + 10)
        end = path.find('.xyz')
        molecule = path[start+1:end]
        
        active_space_string = df.at[i, 'active_space']
        start = active_space_string.find('(')
        end = active_space_string.find(')')
        indeces = active_space_string[start+1:end].split(',')
        active_space = range(int(indeces[0].strip()), int(indeces[1].strip()))
        
        try:
            job = moleculejob(molecule, basis, path, symmetry, n_froz, active_space, spin_sq, charge, device, distributed, shots, layers)
        except:
            print(f"Skipping {molecule} in {basis} basis\n")
            break
        jobs.extend(job)
        
        print(f'{j} OUT OF {len(entries)}')
        
        if distributed:
            jobmetafile = f'./results/LO/{jobmetapath[read]}/{molecule}.xlsx' 
        else:
            jobmetafile = f'./results/SingleQPU/{jobmetapath[read]}/{molecule}.xlsx'
            
        try:
            df_meta = pd.read_excel(jobmetafile)
        except:
            df_meta = pd.DataFrame(columns=['expid', 'jobid', 'backend', 'basis', 'layers', 'shots'])
        
        row = {'expid': [],
               'jobid': [],
               'backend': [],
               'basis': [],
               'layers': [],
               'shots': []}
        
        expid = datetime.datetime.now().strftime("%Y-%m-%d@%H.%M.%S")
        
        for subjob in job:
            # if device == 'fake' or device == 'statevector':
            #     backend = device
                
            # else:
            #     backend = subjob['job'][0].backend().name()
            backend = device

            if distributed:
                # for l in layers:
                row['expid'].append(expid)
                row['jobid'].append(subjob['job'][0])
                row['backend'].append(backend)
                row['basis'].append(basis)
                row['layers'].append(layers[0])
                row['shots'].append(shots[0])
            
            
                row['expid'].append(expid)
                row['jobid'].append(subjob['job'][1])
                row['backend'].append(backend)
                row['basis'].append(basis)
                row['layers'].append(layers[0])
                row['shots'].append(shots[0])
                
            else:
                row['expid'].append(expid)
                row['jobid'].append(subjob['job'])
                row['backend'].append(backend)
                row['basis'].append(basis)
                row['layers'].append(layers[0])
                row['shots'].append(shots[0])
                
        df_meta = pd.concat([df_meta, pd.DataFrame(row)], ignore_index=True)
        df_meta.to_excel(jobmetafile,  index=False)

        j += 1
    
    return jobs

if __name__ == '__main__':
    for l in range(1,11):
        # H2 Chains
        sendjobs('h2n_parameters.xlsx', device='real', entries=[0,], distributed=False, shots=[10000], layers=[l])