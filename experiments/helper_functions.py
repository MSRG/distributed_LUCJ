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

import pandas as pd
import numpy as np

import matplotlib.pyplot as plt
from matplotlib import gridspec

from itertools import product

from qiskit_ibm_runtime import QiskitRuntimeService

from generallucj import LUCJ
from sql_methods import Write_SQL

def populate_db(filename):
    db = Write_SQL()  
    
    if db.initialize(filename):
        print('Success!')
        db.disconnect()
    else:
        print('Failure.')
    return db
    

def send_job(molecule, basis, dbname, layers=1, shots=1000, distributed=False,
              device='fake', optimization_level=3, pattern='heavyhex',
              instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
    db = Write_SQL()
    db.connect(dbname)
    
    key, name, basis, entry = db.readbasis(molecule, basis)[0]
    name, file = db.readmolecule(name)[0]
    
    df = pd.read_excel(file)
    params = df.iloc[entry].to_dict()
    
    active_space = [int(x) for x in re.findall(r'\d+',params['active_space'])]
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
              instance = instance,
              distributed = distributed)
    
    # Get raw circuit to extract meta data
    circuit = qc.circuitsetup()
    print(circuit[0])
    # pass this circuit though to transpile and send the job
    job = qc.setupjob(circuit)

    if distributed:
        coefficients = list[tuple[float]](qc.coefficients)
        for i in range(len(coefficients)):
            coefficients[i] = float(coefficients[i][0])
        gatecounts = dict(circuit[0][0].count_ops())
        cuts = qc.cuts
        lowest_cost = qc.lowest_cost
        overhead = float(qc.overhead)
        jobid = {0:job[0].job_id(),
                 1:job[1].job_id()}
        depth = circuit[0][0].depth()
        n_qubits = qc.num_qubits
        two_qubit_depth = circuit[0][0].depth(lambda instr: len(instr.qubits)==2)    
        
        with open(f'results/LO/metadata/{jobid[0]}.json', 'w') as file:
            json.dump({'jobid': jobid,
                'coefficients': coefficients,
                'gatecounts': gatecounts,
                'overhead': overhead,
                'cuts': cuts,
                'n_qubits': n_qubits,
                'depth': depth,
                'two_qubit_depth': two_qubit_depth,
                'lowest_cost': lowest_cost}, file)
        file.close()
        
    else:
        gatecounts = dict(circuit.count_ops())
        cuts = []
        overhead = 0
        lowest_cost = True
        jobid = job.job_id()
        depth = circuit.depth()
        n_qubits = circuit.num_qubits
        two_qubit_depth = circuit.depth(lambda instr: len(instr.qubits)==2)
        with open(f'results/SingleQPU/metadata/{jobid}.json', 'w') as file:
            json.dump({'jobid': jobid,
                'gatecounts': gatecounts,
                'n_qubits': n_qubits,
                'depth': depth,
                'two_qubit_depth': two_qubit_depth}, file)
        file.close()

    # TODO: resilliance_level:int=None, 
    if db.writejob(molecule = name, 
                basis = basis, 
                shots = shots, 
                layers = layers, 
                job = jobid, 
                active_space = active_space,
                overhead = overhead,
                depth = depth,
                two_qubit_depth=two_qubit_depth,
                qubit_count = n_qubits,
                optimization_level = optimization_level,
                layout = pattern,
                device = device,
                cuts = len(cuts),
                lowest_cost = lowest_cost):
        db.commit()
    else:
        print("Something went wrong. Aborting; changes not commited.")
    db.disconnect()
    # print(job.job_id())
    
    return jobid


def get_job(jobid):
    # save
    return NotImplementedError


def post_process(jobid, parameters):
    # save meta to sql database
    return NotImplementedError


def get_post_process(expid):
    # read meta and data 
    return NotImplementedError


if __name__ == '__main__':
    #populate_db('akr.db')
    send_job('benzene', 'STO-6G', layers=1, shots=10000, distributed=False,
             device='fake')
