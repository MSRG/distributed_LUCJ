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
    
def _combine_dicts(dict1, dict2):
    result = {}
    dict1keys = dict1.keys()
    dict2keys = dict2.keys()

    for key in dict1keys:
        result[key] = dict1[key]
        if key in dict2keys:
            result[key] += dict2[key]
    
    for key in dict2keys:
        if key not in dict1keys:
            result[key] = dict2[key]
    
    return result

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

    spin_sq = params['spin_sq']
    open_shell = (spin_sq != 0)
    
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
              distributed = distributed,
              open_shell=open_shell)
    
    # Get raw circuit to extract meta data
    circuit = qc.circuitsetup()

    # pass this circuit though to transpile and send the job
    job = qc.setupjob(circuit)

    postprocessing_params = {
        'num_elec_a': qc.num_elec_a,
        'num_elec_b': qc.num_elec_b,
        'hcore': qc.hcore.tolist(),
        'eri': qc.eri.tolist(),
        'open_shell': open_shell,
        'spin_sq': spin_sq,
        'nuclear_repulsion_energy': float(qc.nuclear_repulsion_energy)
    }

    if distributed:
        coefficients = list[tuple[float]](qc.coefficients)
        for i in range(len(coefficients)):
            coefficients[i] = float(coefficients[i][0])
        gatecounts_alpha = dict(circuit[0][0].count_ops())
        gatecounts_beta = dict(circuit[1][0].count_ops())
        gatecounts = _combine_dicts(gatecounts_alpha, gatecounts_beta)
        cuts = qc.cuts
        lowest_cost = qc.lowest_cost
        overhead = float(qc.overhead)
        jobid = {0:job[0].job_id(),
                 1:job[1].job_id()}
        depth_alpha = circuit[0][0].depth()
        depth_beta = circuit[1][0].depth()
        depth = max(depth_alpha, depth_beta)
        n_qubits = qc.num_qubits
        n_qubits_alpha = qc.num_qubits_alpha
        n_qubits_beta = qc.num_qubits_beta
        two_qubit_depth_alpha = circuit[0][0].depth(lambda instr: len(instr.qubits)==2)
        two_qubit_depth_beta = circuit[1][0].depth(lambda instr: len(instr.qubits)==2)
        two_qubit_depth = max(two_qubit_depth_alpha, two_qubit_depth_beta)

        with open(f'results/LO/metadata/{jobid[0]}_meta.json', 'w') as file:
            json.dump({'circuit_params': {'jobid': jobid,
                'coefficients': coefficients,
                'gatecounts': gatecounts,
                'gatecounts_alpha': gatecounts_alpha,
                'gatecounts_beta': gatecounts_beta,
                'overhead': overhead,
                'cuts': cuts,
                'n_qubits': n_qubits,
                'depth': depth,
                'two_qubit_depth': two_qubit_depth,
                'lowest_cost': lowest_cost},
                'postprocessing_params': postprocessing_params
                }, file)
        file.close()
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
                lowest_cost = lowest_cost, 
                alpha_depth = depth_alpha,
                beta_depth = depth_beta, 
                alpha_qubit_count = n_qubits_alpha,
                beta_qubit_count = n_qubits_beta,
                alpha_two_qubit_count = two_qubit_depth_alpha,
                beta_two_qubit_count = two_qubit_depth_beta
                ):
            db.commit()
        else:
            print("Something went wrong. Aborting; changes not commited.")
        
    else:
        gatecounts = dict(circuit.count_ops())
        jobid = job.job_id()
        depth = circuit.depth()
        n_qubits = circuit.num_qubits
        two_qubit_depth = circuit.depth(lambda instr: len(instr.qubits)==2)
        with open(f'results/SingleQPU/metadata/{jobid}_meta.json', 'w') as file:
            json.dump({'circuit_params': {'jobid': jobid,
                'gatecounts': gatecounts,
                'n_qubits': n_qubits,
                'depth': depth,
                'two_qubit_depth': two_qubit_depth}, 
                'postprocessing_params': postprocessing_params}, file)
        file.close()

        if db.writejob(molecule = name, 
                    basis = basis, 
                    shots = shots, 
                    layers = layers, 
                    job = jobid, 
                    active_space = active_space,
                    depth = depth,
                    two_qubit_depth=two_qubit_depth,
                    qubit_count = n_qubits,
                    optimization_level = optimization_level,
                    layout = pattern,
                    device = device):
            db.commit()
        else:
            print("Something went wrong. Aborting; changes not commited.")
    db.disconnect()    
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
