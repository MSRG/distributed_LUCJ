#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 30 14:13:24 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""

import json
import datetime
import re
import os

import pandas as pd
import numpy as np

import matplotlib.pyplot as plt
from matplotlib import gridspec

from itertools import product

from qiskit_ibm_runtime import QiskitRuntimeService, RuntimeEncoder, RuntimeDecoder

from generallucj import LUCJ
from sql_methods import Write_SQL



class ExperimentManager:
    def __init__(self, db_path,
                 channel='ibm_quantum',
                 instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
        self.db_path = db_path
        self.instance = instance
        self.channel = channel

    def populate_db(self):
        db = Write_SQL()  
        
        if db.initialize(self.db_path):
            print('Success!')
            db.disconnect()
        else:
            print('Failure.')

    def send_job(self, molecule, basis, layers=1, shots=1000, device='fake',
                 distributed=False, optimization_level=3, pattern='heavyhex'):

        db = Write_SQL()
        db.connect(self.db_path)
        
        key, name, basis, entry = db.readbasis(molecule, basis)[0]
        name, file = db.readmolecule(name)[0]
        
        df = pd.read_excel(file)
        params = df.iloc[entry].to_dict()
        
        active_space = [int(x) for x in 
                        re.findall(r'\d+', params['active_space'])]
        active_space_rng = range(active_space[0], active_space[1])

        
        qc = LUCJ(structure = params['structure'],
                  basisset = params['basis'],
                  sym = params['sym'],
                  spin_sq = params['spin_sq'],
                  charge = params['charge'],
                  n_froz = params['n_froz'],
                  device = device,
                  active_space = active_space_rng,
                  optimization_level= optimization_level,
                  pattern = pattern,
                  instance = self.instance,
                  distributed = distributed)
        
        # Get raw circuit to extract meta data
        circuit = qc.circuitsetup()
        print(circuit[0])
        
        # pass this circuit though to transpile and send the job
        job = qc.setupjob(circuit)

        if distributed:
            cuts = qc.coefficients
            overhead = qc.getoverhead()
            jobid = {0:job[0].job_id(),
                     1:job[1].job_id()}
            depth = circuit[0].depth()
            n_qubits = circuit[0].num_qubits 
            
        else:
            cuts = 0
            overhead = 0
            jobid = job.job_id()
            depth = circuit.depth()
            n_qubits = circuit.num_qubits
        
        db.writejob(molecule = name, 
                    basis = basis, 
                    shots = shots, 
                    layers = layers, 
                    job = jobid, 
                    distributed = distributed, 
                    active_space = active_space,
                    overhead = overhead,
                    depth = depth,
                    qubit_count = n_qubits,
                    optimization_level = optimization_level,
                    layout = pattern,
                    device = device,
                    cuts = cuts)
        
        db.commit()
        db.disconnect()
        print(job.job_id())
        
        return jobid
    
    def get_job(self, jobid):
        db = Write_SQL()
        db.connect(self.db_path)
        
        job_data = db.getjobinfo(jobid)
        
        path = os.getcwd()
        
        service = QiskitRuntimeService(
            channel=self.channel,
            instance=self.instance)
        
        # Check if query was executed successfully
        if isinstance(job_data, bool):
            print('Job does not exist')
        
            return False
        
        # Check if distributed job and find relevant path
        distributed = job_data['distributed']
        
        if distributed:
            path = f'{path}/LO/Raw/'
            
            result = db.raw_sql_query(f'''SELECT * FROM job0, job1 
                                          FROM DistributedJob 
                                          WHERE job0 = {jobid}''')
                                          
            jobid = {0 : result[0],
                     1 : result[1]}

        else:
            path = f'{path}/SingleQPU/Raw/'
        
        # Check if the raw results of the job have been saved. If not, save
        # them, otherwise, load them. Perform SQL query to get job meta data
        # and any existing post processed results.
        if not os.path.isfile(f'{path}/{jobid}-result.json'):
            try:
                if distributed:
                    job0_results = service.job(jobid[0]).result()
                    job1_results = service.job(jobid[1]).result()

                    job_results = {0 : job0_results,
                                   1 : job1_results}
                    
                    with open(f'{path}/{jobid[0]}-result.json', "w") as file:
                        json.dump(job0_results, file, cls=RuntimeEncoder)
                        
                    with open(f'{path}/{jobid[1]}-result.json', "w") as file:
                        json.dump(job1_results, file, cls=RuntimeEncoder)
                    
                    
                else:
                    job_results = service.job(jobid).result()
                    
                    with open(f'{path}/{jobid}-result.json', "w") as file:
                        json.dump(job_results, file, cls=RuntimeEncoder)
                    
                return job_data, job_results
            
            
            except Exception as e:
               print(e)
               return False
        try:
            if distributed:
                with open(f'{path}/{jobid[0]}-result.json' "r") as file:
                    result0 = json.load(file, cls=RuntimeDecoder)
                    
                with open(f'{path}/{jobid[1]}-result.json', "r") as file:
                    result1 = json.load(file, cls=RuntimeDecoder)
                    
                job_results = {0 : result0,
                               1 : result1}
                
            else:
                with open(f'{path}/{jobid}-result.json', "r") as file:
                    job_results = json.load(file, cls=RuntimeDecoder)
                    
            
            return job_data, job_results
        except Exception as e:
           print(e)
           return False

    def post_process(self, jobid, parameters):
        expid = ''
        # save meta to sql database
        return expid


    def get_post_process(self, pid):
        # read meta and data 
        return NotImplementedError


# def populate_db(filename):
#     db = Write_SQL()  
    
#     if db.initialize(filename):
#         print('Success!')
#         db.disconnect()
#     else:
#         print('Failure.')
    
# def send_job(molecule, basis, layers=1, shots=1000, distributed=False,
#              device='fake', optimization_level=3, pattern='heavyhex',
#              instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
#     db = Write_SQL()
#     db.connect('akr.db')
    
#     key, name, basis, entry = db.readbasis(molecule, basis)[0]
#     name, file = db.readmolecule(name)[0]
    
#     df = pd.read_excel(file)
#     params = df.iloc[entry].to_dict()
    
#     active_space = [int(x) for x in re.findall(r'\d+',params['active_space'])]
#     active_space_rng = range(active_space[0], active_space[1])

    
#     qc = LUCJ(structure = params['structure'],
#               basisset = params['basis'],
#               sym = params['sym'],
#               spin_sq = params['spin_sq'],
#               charge = params['charge'],
#               n_froz = params['n_froz'],
#               device = device,
#               active_space = active_space_rng,
#               optimization_level= optimization_level,
#               pattern = pattern,
#               instance = instance,
#               distributed = distributed)
    
#     # Get raw circuit to extract meta data
#     circuit = qc.circuitsetup()
#     print(circuit[0])
    
#     # pass this circuit though to transpile and send the job
#     job = qc.setupjob(circuit)

#     if distributed:
#         cuts = qc.coefficients
#         overhead = qc.getoverhead()
#         jobid = {0:job[0].job_id(),
#                  1:job[1].job_id()}
#         depth = circuit[0].depth()
#         n_qubits = circuit[0].num_qubits 
        
#     else:
#         cuts = 0
#         overhead = 0
#         jobid = job.job_id()
#         depth = circuit.depth()
#         n_qubits = circuit.num_qubits
    
#     db.writejob(molecule = name, 
#                 basis = basis, 
#                 shots = shots, 
#                 layers = layers, 
#                 job = jobid, 
#                 distributed = distributed, 
#                 active_space = active_space,
#                 overhead = overhead,
#                 depth = depth,
#                 qubit_count = n_qubits,
#                 optimization_level = optimization_level,
#                 layout = pattern,
#                 device = device,
#                 cuts = cuts)
#     db.commit()
#     db.disconnect()
#     print(job.job_id())
    
#     return jobid


# def get_job(jobid):
#     # save
#     return NotImplementedError


# def post_process(jobid, parameters):
#     # save meta to sql database
#     return NotImplementedError


# def get_post_process(expid):
#     # read meta and data 
#     return NotImplementedError


if __name__ == '__main__':
    #populate_db('akr.db')
    send_job('benzene', 'STO-6G', layers=1, shots=10000, distributed=False,
             device='fake')
