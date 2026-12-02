#!/usr/bin/env python3

# -*- coding: utf-8 -*-
"""
Created on Fri May 30 14:13:24 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""

import json
import re
import os
import jax
from tqdm import tqdm
import pandas as pd
import numpy as np

import matplotlib.pyplot as plt
from matplotlib import gridspec

from itertools import product
from joblib import Parallel, delayed
from functools import partial

from qiskit_ibm_runtime import QiskitRuntimeService, RuntimeEncoder, RuntimeDecoder
from qiskit_addon_sqd.counts import counts_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion
from qiskit_addon_sqd.fermion import (
    SCIResult,
    diagonalize_fermionic_hamiltonian,
    solve_sci_batch,
)
from qiskit_addon_sqd.subsampling import postselect_and_subsample
from qiskit.primitives import BitArray

from generallucj import LUCJ
from sql_methods import Write_SQL


import pyscf
import pyscf.cc
import pyscf.mcscf
# try:
#     from qiskit_addon_dice_solver import solve_sci_batch
#     from qiskit_addon_dice_solver import solve_fermion as solve_fermion_dice
#     from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, SCIResult
# except Exception as e:
#     print(e)
#     print("Unable to install packages needed for post_process_dice. Please use post_process instead.")

class ExperimentManager:
    def __init__(self, db_path,
                 backend_name = 'default',
                 channel='ibm_quantum',
                 instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
        self.db_path = db_path
        self.instance = instance
        self.channel = channel
        self.backend_name = backend_name
        
        if not os.path.isfile(db_path):
            print('Initializing Database...')
            self._populate_db()
            
        # self.db = Write_SQL()
        
    def __str__(self):
        output = '========== Experiment Manager ==========\n'
        output += f'Database File : {self.db_path}\n'
        output += f'IBM Backend : {self.backend_name}\n'
        output += f'IBM Channel : {self.channel}\n'
        output += f'IBM Instance : {self.instance}\n'
        output += '========================================'
        return output
    
    def _populate_db(self):
        db = Write_SQL()  
        
        if db.initialize(self.db_path):
            print('Success!')
            db.disconnect()
        else:
            print('Failure.')
    
    def _combine_dicts(self, dict1, dict2):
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
    
    def _query_table_df(self, tablename, index_col=None, filters=None):
        db = Write_SQL()
        db.connect(self.db_path)
        df = db.df_from_table(tablename, index_col)
        db.disconnect()

        return df
    
    def molecule_df(self, filters=None):
        df = self._query_table_df('MoleculeBasis', index_col='mid', filters=filters)
        
        return df
    
    def job_df(self, filters=None, molecule=None, basis=None):        
        df = self._query_table_df('Job', index_col='job', filters=filters)
        
        if (molecule is not None) or (basis is not None):
            try:
                df_molecule = self.molecule_df()
                mid = df_molecule[(df_molecule['name'] == molecule) & 
                                  (df_molecule['basis'] == basis)].index.values[0]
            except Exception as e:
                print(f'Error {e}')
                return False
            df = df[(df['molecule'] == mid)]

        return df
    
    def experiment_df(self, filters=None):
        df = self._query_table_df('ProcessedResult', index_col='pid', filters=filters)
        
        return df
     
    def master_df(self, molecule=None, basis=None, energy=False):
        df_jobs = self.job_df(molecule=molecule, basis=basis)
        df_exp = self.experiment_df()
        
        if df_jobs.empty:
            print('You have no jobs! Run some jobs first.')
            return False

        elif df_exp.empty:
            print('You have not processed your jobs! Returning job table instead.')
            return df_jobs      


        df = pd.merge(df_jobs, df_exp, left_index=True, 
                      right_on='job', suffixes=('_job', '_processed'))

        if energy:
            try:
                df_energy = self.energy_df(df)
                if df_energy is False:
                    print('Energies could not be calculated. Ensure results have been post processed.')
                    
                df = pd.merge(df, df_energy, on='pid', how='left')
            except Exception as e:
                print(f'Energies could not be calculated. Ensure results have been post processed | {e}')
        
        return df
    
    
    def energy_df(self, df_master):
        df = pd.DataFrame(columns=['pid', 'energy', 'iteration_num'])
        
        for pid in df_master.index:
            try:
                final = self.get_post_process(pid)   
            except Exception as e:
                print(f'Could not get post processed result, please ensure it exists | {e}')
                return False
            
            # GMJ 10/27/25 updated e_hist
            try:
                e_hist = np.array([[j['energy'] for j in iters] for iters in final[1]['results']]).flatten()
            except:
            # Old sqd: 
                e_hist = np.array(final[1]['e_hist'])
        
            new_row = []
            for i, v in enumerate(e_hist):
                nrg = np.average(v)
                new_row.append({'pid': pid, 
                                'energy': nrg, 
                                'iteration_num': i+1})
                
            new_row = pd.DataFrame(new_row)
            df = pd.concat([df, new_row], ignore_index=True)
    
        return df

    def get_job_metadata(self, jobid, distributed=False):
        try:
            if distributed:
                with open(f'./results/metadata/{jobid[0]}_meta.json') as f:
                    meta0 = json.load(f)
                    
                with open(f'./results/metadata/{jobid[1]}_meta.json') as f:
                    meta1 = json.load(f)
                
                meta = {0 : meta0,
                        1 : meta1}
                
            else:
                with open( f'./results/metadata/{jobid}_meta.json') as f:
                    meta = json.load(f)
                    
            return meta
        
        except Exception as e:
            print('Something went wrong.')
            print(e)
            return False

    def prepare_job(self, molecule, basis, layers=1, shots=1000, distributed=False, 
                 optimization_level=3, pattern='heavyhex',
                 device=None, show_circuit=False):
        return NotImplementedError

        
    def debug_job(self, molecule, basis, layers=1, shots=1000, distributed=False, 
                 optimization_level=3, pattern='heavyhex',
                 device=None, show_circuit=False, verbose=False, fractional_gates=False, note=None, n_electrons=None, n_orbitals=None):
        db = Write_SQL()
        db.connect(self.db_path)
        

    
        key, name, basis, entry = db.readbasis(molecule, basis)[0]
        name, file = db.readmolecule(name)[0]
        df = pd.read_excel(file)
        params = df.iloc[entry].to_dict()
        spin_sq = params['spin_sq']
        open_shell = (spin_sq != 0)
        if n_orbitals is None:
            active_space_rng = eval(params['active_space'])
        else:
            active_space_rng = None

        qc = LUCJ(structure = params['structure'],
                  basisset = params['basis'],
                  sym = params['sym'],
                  spin_sq = params['spin_sq'],
                  charge = params['charge'],
                  n_froz = params['n_froz'],
                  layers=layers,
                  device = device,
                  backend_name = self.backend_name,
                  active_space = active_space_rng,
                  optimization_level= optimization_level,
                  pattern = pattern,
                  instance = self.instance,
                  distributed = distributed,
                  open_shell = open_shell,
                  channel = self.channel,
                  n_electrons=n_electrons,
                  n_orbitals=n_orbitals, 
                  fractional_gates=fractional_gates)
        
        # Get raw circuit to extract meta data
        circuit = qc.circuitsetup(verbose)
        # print(circuit.draw("text",fold=-1))
        
        if show_circuit:
            print(circuit.decompose(reps=3).draw(output='text',fold=-1))

        # pass this circuit though to transpile and send the job
        if not distributed:
            circuit.measure_all()
        isa_circuit = qc.transpile(circuit, verbose)


        
        # job = qc.run_device(isa_circuit)

        postprocessing_params = {
            'num_elec_a': qc.num_elec_a,
            'num_elec_b': qc.num_elec_b,
            'hcore': qc.hcore.tolist(),
            'eri': qc.eri.tolist(),
            'open_shell': open_shell,
            'spin_sq': spin_sq,
            'nuclear_repulsion_energy': float(qc.nuclear_repulsion_energy),
            'num_orbitals': int(qc.num_orbitals)
        }

        
       
        depth = isa_circuit.depth()
        two_qubit_depth = isa_circuit.depth(lambda instr: len(instr.qubits)==2)
        two_qubit_count = isa_circuit.num_nonlocal_gates()
        # print("GMJ: ",two_qubit_depth,two_qubit_count)
        # with open(f'results/metadata/{jobid}_meta.json', 'w') as file:
        #     json.dump({'circuit_params': {'jobid': jobid,
        #         'gatecounts': gatecounts,
        #         'n_qubits': n_qubits,
        #         'depth': depth,
        #         'two_qubit_depth': two_qubit_depth,
        #         'two_qubit_count': two_qubit_count}, 
        #         'postprocessing_params': postprocessing_params}, file)
        # active_space_rng = qc.active_space

        print('depth', depth,'two_qubit_depth', two_qubit_depth,'two_qubit_count', two_qubit_count)
        
        db.disconnect()
        
        return None


        

    def spoof_meta(self, molecule, basis, jobid, layers=1, shots=1000, distributed=False, 
                 optimization_level=3, pattern='heavyhex',
                 device=None, show_circuit=False, verbose=False, fractional_gates=False, note=None, n_electrons=None, n_orbitals=None):
        
        db = Write_SQL()
        db.connect(self.db_path)
        
        if device is None:
            if self.backend_name == 'default':
                device = 'real'
            elif self.backend_name == 'fake':
                device = 'fake'
            elif self.backend_name == 'statevector':
                device = 'statevector'
        
        key, name, basis, entry = db.readbasis(molecule, basis)[0]
        name, file = db.readmolecule(name)[0]
        df = pd.read_excel(file)
        params = df.iloc[entry].to_dict()
        spin_sq = params['spin_sq']
        open_shell = (spin_sq != 0)
        if n_orbitals is None:
            active_space_rng = eval(params['active_space'])
        else:
            active_space_rng = None

        qc = LUCJ(structure = params['structure'],
                  basisset = params['basis'],
                  sym = params['sym'],
                  spin_sq = params['spin_sq'],
                  charge = params['charge'],
                  n_froz = params['n_froz'],
                  device = device,
                  layers=layers,
                  backend_name = self.backend_name,
                  active_space = active_space_rng,
                  optimization_level= optimization_level,
                  pattern = pattern,
                  instance = self.instance,
                  distributed = distributed,
                  open_shell = open_shell,
                  channel = self.channel,
                  n_electrons=n_electrons,
                  n_orbitals=n_orbitals, 
                  fractional_gates=fractional_gates)
        
        # Get raw circuit to extract meta data
        circuit = qc.circuitsetup(verbose)
        
        if show_circuit:
            print(circuit.decompose(reps=3).draw(output='text',fold=-1))

        # pass this circuit though to transpile and send the job
        if not distributed:
            circuit.measure_all()
        isa_circuit = qc.transpile(circuit, verbose)
        # job = qc.run_device(isa_circuit)
        
        
        service = QiskitRuntimeService(
            channel=self.channel,
            instance=self.instance
        )          
        job = service.job(jobid)
        
        
        

        postprocessing_params = {
            'num_elec_a': qc.num_elec_a,
            'num_elec_b': qc.num_elec_b,
            'hcore': qc.hcore.tolist(),
            'eri': qc.eri.tolist(),
            'open_shell': open_shell,
            'spin_sq': spin_sq,
            'nuclear_repulsion_energy': float(qc.nuclear_repulsion_energy),
            'num_orbitals': int(qc.num_orbitals)
        }

        if distributed:
          
            job=service.jobs(session_id=job.session_id)
            
            coefficients = list[tuple[float]](qc.coefficients)
            
            for i in range(len(coefficients)):
                coefficients[i] = float(coefficients[i][0])
                
            gatecounts_alpha = dict(circuit[0][0].count_ops())
            gatecounts_beta = dict(circuit[1][0].count_ops())
            
            gatecounts = self._combine_dicts(gatecounts_alpha, gatecounts_beta)
            
            cuts = qc.cuts
            lowest_cost = qc.lowest_cost
            overhead = float(qc.overhead)
            
            jobid = {0:job[0].job_id(),
                     1:job[1].job_id()}
            
            depth_alpha = isa_circuit[0][0].depth()
            depth_beta = isa_circuit[1][0].depth()
            depth = max(depth_alpha, depth_beta)

            n_qubits = qc.num_qubits
            n_qubits_alpha = qc.num_qubits_alpha
            n_qubits_beta = qc.num_qubits_beta
            
            two_qubit_depth_alpha = isa_circuit[0][0].depth(lambda instr: len(instr.qubits)==2)
            two_qubit_depth_beta = isa_circuit[1][0].depth(lambda instr: len(instr.qubits)==2)
            two_qubit_depth = max(two_qubit_depth_alpha, two_qubit_depth_beta)

            two_qubit_count_alpha = isa_circuit[0][0].num_nonlocal_gates()
            two_qubit_count_beta = isa_circuit[1][0].num_nonlocal_gates()
            two_qubit_count = two_qubit_count_alpha + two_qubit_count_beta
            
            if verbose:
                print(f"Alpha circuit depth: {depth_alpha}")
                print(f"Beta circuit depth: {depth_beta}")
                print(f"Alpha two qubit depth: {two_qubit_depth_alpha}")
                print(f"Beta two qubit depth: {two_qubit_depth_beta}")
            
            with open(f'./results/metadata/{jobid[1]}_meta.json', 'w') as file:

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
                            'lowest_cost': lowest_cost, 
                            'two_qubit_count': two_qubit_count,
                            'two_qubit_count_alpha': two_qubit_count_alpha,
                            'two_qubit_count_beta': two_qubit_count_beta},
                            'postprocessing_params': postprocessing_params
                            }, file)
            
   
                
            if active_space_rng is None:
                active_space_rng = qc.active_space
            


        else:
            gatecounts = dict(circuit.count_ops())
            depth = isa_circuit.depth()
            n_qubits = circuit.num_qubits
            two_qubit_depth = isa_circuit.depth(lambda instr: len(instr.qubits)==2)
            two_qubit_count = isa_circuit.num_nonlocal_gates()
            # print("GMJ: ",two_qubit_depth,two_qubit_count)
            print("writing: ",f'./results/metadata/{jobid}_meta.json')
            with open(f'results/metadata/{jobid}_meta.json', 'w') as file:
                json.dump({'circuit_params': {'jobid': jobid,
                    'gatecounts': gatecounts,
                    'n_qubits': n_qubits,
                    'depth': depth,
                    'two_qubit_depth': two_qubit_depth,
                    'two_qubit_count': two_qubit_count}, 
                    'postprocessing_params': postprocessing_params}, file)
            if active_space_rng is None:
                active_space_rng = qc.active_space


        
        if distributed:
            # Only the first jobid matters for a distributed job
            jobid = jobid[0]
        
        db.disconnect()
        
        # return jobid 

        
    def send_job(self, molecule, basis, layers=1, shots=1000, distributed=False, 
                 optimization_level=3, pattern='heavyhex',
                 device=None, show_circuit=False, verbose=False, fractional_gates=False, note=None, n_electrons=None, n_orbitals=None):
        db = Write_SQL()
        db.connect(self.db_path)
        
        if device is None:
            if self.backend_name == 'default':
                device = 'real'
            elif self.backend_name == 'fake':
                device = 'fake'
            elif self.backend_name == 'statevector':
                device = 'statevector'
        print(molecule, basis)
        key, name, basis, entry = db.readbasis(molecule, basis)[0]
        name, file = db.readmolecule(name)[0]
        df = pd.read_excel(file)
        params = df.iloc[entry].to_dict()
        spin_sq = params['spin_sq']
        open_shell = (spin_sq != 0)
        if n_orbitals is None:
            active_space_rng = eval(params['active_space'])
        else:
            active_space_rng = None

        qc = LUCJ(structure = params['structure'],
                  basisset = params['basis'],
                  sym = params['sym'],
                  spin_sq = params['spin_sq'],
                  charge = params['charge'],
                  n_froz = params['n_froz'],
                  device = device,
                  layers=layers,
                  backend_name = self.backend_name,
                  active_space = active_space_rng,
                  optimization_level= optimization_level,
                  pattern = pattern,
                  instance = self.instance,
                  distributed = distributed,
                  open_shell = open_shell,
                  channel = self.channel,
                  n_electrons=n_electrons,
                  n_orbitals=n_orbitals, 
                  fractional_gates=fractional_gates)
        
        # Get raw circuit to extract meta data
        circuit = qc.circuitsetup(verbose)
        
        if show_circuit:
            print(circuit.decompose(reps=3).draw(output='text',fold=-1))

        # pass this circuit though to transpile and send the job

        isa_circuit = qc.transpile(circuit, verbose)
        if verbose:
            print("About to run device")
        job = qc.run_device(isa_circuit)

        postprocessing_params = {
            'num_elec_a': qc.num_elec_a,
            'num_elec_b': qc.num_elec_b,
            'hcore': qc.hcore.tolist(),
            'eri': qc.eri.tolist(),
            'open_shell': open_shell,
            'spin_sq': spin_sq,
            'nuclear_repulsion_energy': float(qc.nuclear_repulsion_energy),
            'num_orbitals': int(qc.num_orbitals)
        }

        if distributed:
            coefficients = list[tuple[float]](qc.coefficients)
            
            for i in range(len(coefficients)):
                coefficients[i] = float(coefficients[i][0])
                
            gatecounts_alpha = dict(circuit[0][0].count_ops())
            gatecounts_beta = dict(circuit[1][0].count_ops())
            
            gatecounts = self._combine_dicts(gatecounts_alpha, gatecounts_beta)
            
            cuts = qc.cuts
            lowest_cost = qc.lowest_cost
            overhead = float(qc.overhead)
            
            jobid = {0:job[0].job_id(),
                     1:job[1].job_id()}
            
            depth_alpha = isa_circuit[0][0].depth()
            depth_beta = isa_circuit[1][0].depth()
            depth = max(depth_alpha, depth_beta)

            n_qubits = qc.num_qubits
            n_qubits_alpha = qc.num_qubits_alpha
            n_qubits_beta = qc.num_qubits_beta
            
            two_qubit_depth_alpha = isa_circuit[0][0].depth(lambda instr: len(instr.qubits)==2)
            two_qubit_depth_beta = isa_circuit[1][0].depth(lambda instr: len(instr.qubits)==2)
            two_qubit_depth = max(two_qubit_depth_alpha, two_qubit_depth_beta)

            two_qubit_count_alpha = isa_circuit[0][0].num_nonlocal_gates()
            two_qubit_count_beta = isa_circuit[1][0].num_nonlocal_gates()
            two_qubit_count = two_qubit_count_alpha + two_qubit_count_beta
            
            if verbose:
                print(f"Alpha circuit depth: {depth_alpha}")
                print(f"Beta circuit depth: {depth_beta}")
                print(f"Alpha two qubit depth: {two_qubit_depth_alpha}")
                print(f"Beta two qubit depth: {two_qubit_depth_beta}")

            with open(f'./results/metadata/{jobid[0]}_meta.json', 'w') as file:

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
                            'lowest_cost': lowest_cost, 
                            'two_qubit_count': two_qubit_count,
                            'two_qubit_count_alpha': two_qubit_count_alpha,
                            'two_qubit_count_beta': two_qubit_count_beta},
                            'postprocessing_params': postprocessing_params
                            }, file)
            if active_space_rng is None:
                active_space_rng = qc.active_space
            
            if db.writejob(molecule = name, 
                           basis = basis, 
                           shots = qc.shots, 
                           layers = layers, 
                           job = jobid, 
                           active_space = list(active_space_rng),
                           overhead = overhead,
                           depth = depth,
                           two_qubit_depth=two_qubit_depth,
                           qubit_count = n_qubits,
                           optimization_level = optimization_level,
                           layout = pattern,
                           device = qc.backend_name,
                           cuts = len(cuts),
                           lowest_cost = lowest_cost, 
                           alpha_depth = depth_alpha,
                           beta_depth = depth_beta, 
                           alpha_qubit_count = n_qubits_alpha,
                           beta_qubit_count = n_qubits_beta,
                           alpha_two_qubit_depth = two_qubit_depth_alpha,
                           beta_two_qubit_depth = two_qubit_depth_beta,
                           alpha_two_qubit_count = two_qubit_count_alpha,
                           beta_two_qubit_count = two_qubit_count_beta,
                           two_qubit_count= two_qubit_count,
                           subexperiments = len(coefficients),
                ): db.commit()
            
            else:
                print("Something went wrong. Aborting; changes not commited.")

            if note is not None:
                if db.addnote(jobid[0], note): db.commit()
                else:
                    print("Something went wrong when adding a note. Aborting; changes not commited.")
        else:
            gatecounts = dict(circuit.count_ops())
            jobid = job.job_id()
            depth = isa_circuit.depth()
            n_qubits = circuit.num_qubits
            two_qubit_depth = isa_circuit.depth(lambda instr: len(instr.qubits)==2)
            two_qubit_count = isa_circuit.num_nonlocal_gates()
            # print("GMJ: ",two_qubit_depth,two_qubit_count)
            with open(f'results/metadata/{jobid}_meta.json', 'w') as file:
                json.dump({'circuit_params': {'jobid': jobid,
                    'gatecounts': gatecounts,
                    'n_qubits': n_qubits,
                    'depth': depth,
                    'two_qubit_depth': two_qubit_depth,
                    'two_qubit_count': two_qubit_count}, 
                    'postprocessing_params': postprocessing_params}, file)
            if active_space_rng is None:
                active_space_rng = qc.active_space

            if db.writejob(molecule = name, 
                           basis = basis, 
                           shots = shots, 
                           layers = layers, 
                           job = jobid, 
                           active_space = active_space_rng,
                           depth = depth,
                           two_qubit_depth=two_qubit_depth,
                           qubit_count = n_qubits,
                           optimization_level = optimization_level,
                           layout = pattern,
                           device = qc.backend_name,
                           two_qubit_count=two_qubit_count
                          ): db.commit()
            else:
                print("Something went wrong. Aborting; changes not commited.")

            if note is not None:
                if db.addnote(jobid, note): db.commit()
                else:
                    print("Something went wrong when adding a note. Aborting; changes not commited.")
        if device == 'fake':
            if distributed:
                with open(f'./results/raw/{jobid[0]}_raw.json', "w") as file:
                    json.dump(job[0].result(), file, cls=RuntimeEncoder)
                    
                with open(f'./results/raw/{jobid[1]}_raw.json', "w") as file:
                    json.dump(job[1].result(), file, cls=RuntimeEncoder)
                    
                
            else:
                with open(f'./results/raw/{jobid}_raw.json', "w") as file:
                    json.dump(job.result(), file, cls=RuntimeEncoder)
        
        if distributed:
            # Only the first jobid matters for a distributed job
            jobid = jobid[0]
        
        db.disconnect()
        
        return jobid
    
    
    def send_jobs_from_file(self, path):
        with open(path, "r") as f:
            job_data = json.load(f)
        
        jobid = []
        for j in job_data:
            jobid.append(self.send_job(**j))

        return jobid

    def get_job_online(self, jobid,distributed=False):
        service = QiskitRuntimeService(
            channel=self.channel,
            instance=self.instance)
        job_results = None   # stays None until the job(s) are done

        if distributed:
            job = service.job(jobid)
            # service.jobs() lists newest first; alpha (label 0) is the job submitted first.
            jobs = sorted(service.jobs(session_id=job.session_id), key=lambda j: j.creation_date)
            if len(jobs) == 2 and jobs[0].done() and jobs[1].done():
                job_results = {0: jobs[0].result(),
                               1: jobs[1].result()}

        else:
            job = service.job(jobid)
            if job.done():
                job_results = job.result()
            

        if job_results is not None:
            if distributed:
                a_res = job_results[0]
                b_res = job_results[1]
            
                # One dict per subexperiment of beta|alpha strings -> signed shot counts: each shot
                # carries (-1)**parity of both halves' qpd_measurements (see
                # dlucj.generallucj.signed_subexperiment_counts). The coefficient-weighted sums in
                # post_process*() below are only correct with these signed counts.
                from dlucj.generallucj import signed_subexperiment_counts
                counts = [signed_subexperiment_counts(a.data, b.data) for a, b in zip(a_res, b_res)]
            else:
                pub_result = job_results[0]
                counts = pub_result.data.meas.get_counts()
        else: 
            counts = None

            
        return counts        
    
    def get_job(self, jobid):
        if isinstance(jobid, list) or isinstance(jobid, np.ndarray):
            raw_result_dict = {}
            for j in jobid:
                try:
                    raw_result_dict[j] = self.get_job(j)
                    
                except Exception as e:
                    print(f'There was an issue with jobid: {j}')
                    print(e)
                    print('Continuing to next jobid.')
                
            return raw_result_dict
        
        db = Write_SQL()
        db.connect(self.db_path)
        
        job_data = db.getjobinfo(jobid)

        # service = QiskitRuntimeService(
        #     channel=self.channel,
        #     instance=self.instance)
        service = QiskitRuntimeService(
            channel='ibm_quantum_platform',
            instance=os.environ.get('IBM_QUANTUM_INSTANCE')
        )        
        
        # Check if query was executed successfully
        if isinstance(job_data, bool):
            print('Job does not exist')
            db.disconnect()
            return False

        
        # Check if distributed job and find relevant path
        distributed = job_data['distributed']
        
        
        # Check if the raw results of the job have been saved. If not, save
        # them, otherwise, load them. Perform SQL query to get job meta data
        # and any existing post processed results.
        if not os.path.isfile(f'./results/raw/{jobid}_raw.json'):
            print(service)
            # try:
            if distributed:
                # jobid = {0 : job_data['job0'],
                #          1 : job_data['job1']}
                # print("JOBIDs",jobid)
                # job0 = service.job(jobid[0])
                # job1 = service.job(jobid[1])
                # print("JOBS",job0,job1)
                # try:
                job = service.job(jobid)
                jobid = dict(zip([0,1],service.jobs(session_id=job.session_id)))
                job0 = jobid[0]
                job1 = jobid[1]

                if job0.done() and job1.done():
                    job0_results = job0.result()
                    job1_results = job1.result()


                    job_results = {0 : job0_results,
                                   1 : job1_results}
                    
                    with open(f'./results/raw/{jobid[0]}_raw.json', "w") as file:
                        json.dump(job0_results, file, cls=RuntimeEncoder)
                        
                    with open(f'./results/raw/{jobid[1]}_raw.json', "w") as file:
                        json.dump(job1_results, file, cls=RuntimeEncoder)
                else:
                    print(f'Job {jobid[0]} and/or {jobid[1]} not finished running. Please come back later for the results.')
                    job_results = None 
            else:
                job = service.job(jobid)
                if job.done():
                    job_results = job.result()
                    
                    with open(f'./results/raw/{jobid}_raw.json', "w") as file:
                        json.dump(job_results, file, cls=RuntimeEncoder)
                else:
                    print(f'Job {jobid} not finished running. Please come back later for the results.')
                    job_results = None
            
            # except Exception as e:
            #    print(e)
            #    print('Some Error???')
            #    return False
           
            
        else:
            try:
                if distributed:
                    jobid = {0 : job_data['job0'],
                             1 : job_data['job1']}
                    
                    with open(f'./results/raw/{jobid[0]}_raw.json', "r") as file:
                        result0 = json.load(file, cls=RuntimeDecoder)
                        
                    with open(f'./results/raw/{jobid[1]}_raw.json', "r") as file:
                        result1 = json.load(file, cls=RuntimeDecoder)
                        
                    job_results = {0 : result0,
                                   1 : result1}
                
                else:
                    with open(f'./results/raw/{jobid}_raw.json', "r") as file:
                        job_results = json.load(file, cls=RuntimeDecoder)
                        
            except Exception as e:
                print(e)
                db.disconnect()
                return False
        
        if job_results is not None:
            if distributed:
                a_res = job_results[0]
                b_res = job_results[1]
            
                # One dict per subexperiment of beta|alpha strings -> signed shot counts: each shot
                # carries (-1)**parity of both halves' qpd_measurements (see
                # dlucj.generallucj.signed_subexperiment_counts). The coefficient-weighted sums in
                # post_process*() below are only correct with these signed counts.
                from dlucj.generallucj import signed_subexperiment_counts
                counts = [signed_subexperiment_counts(a.data, b.data) for a, b in zip(a_res, b_res)]
            else:
                pub_result = job_results[0]
                counts = pub_result.data.meas.get_counts()
        else: counts = None
        
        db.disconnect()
        return job_data, job_results, counts

    def _batch_helper(self, hcore, eri, open_shell, spin_sq, nuclear_repulsion_energy, batches, max_davidson_cycles, j):
        energy_sci, coeffs_sci, avg_occs, spin = solve_fermion(
            batches[j],
            hcore,
            eri,
            open_shell=open_shell,
            spin_sq=spin_sq,
            max_cycle=max_davidson_cycles,
        )
        energy_sci += nuclear_repulsion_energy

        return energy_sci, spin, avg_occs, coeffs_sci

    def post_process_scratch(self, jobid, params,name, basis, data_df, distributed=False, num_jobs=1):
        # default = {'iterations' : 10,   # Number of SQD iterations
        #            'batches' : 5,      # Number of batches
        #            'samples' : 20000,  # Number of samples per batch
        #            'davidson' : 200    # Maximum number of Davidson Cycles
        #            }
        # params = default.update(params)
        job_query = self.get_job(jobid)
        if job_query is False:
            print('Job Not Found')
            return False
        job_data, job_results, counts = job_query            
    
        
        # if counts is None:
        #     print("Couldn't retrieve counts")
        #     return False
    
        # Check if distributed job and find relevant path
        # distributed = job_data['distributed']
        
        # try:
        # Get Post Processing Parameters from intial circuit compiliation
        with open(f'./results/metadata/{jobid}_meta.json') as f:
            meta = json.load(f)
        
        
        founddf = data_df[(data_df['name']==name)&(data_df['basis']==basis)]
        structure=str(*founddf['structure'].values)
        symmetry=str(*founddf['sym'].values)
        spin=int(*founddf['spin_sq'].values)
        charge=int(*founddf['charge'].values)
        n_froz = int(*founddf['n_froz'].values)
        active_space = eval(*founddf['active_space'].values)
        num_orbitals = len(active_space)
        
        num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
        num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
        
        # num_orbitals = hcore.shape[0]
        
        mol = pyscf.gto.Mole()
        
        mol.build(
            atom=structure,
            basis=basis,
            symmetry=symmetry,
            spin=spin,
            charge=charge
        )
    
        if spin==0:
            scf = pyscf.scf.RHF(mol).run()
        else:
            scf = pyscf.scf.UHF(mol).run()
        
    
        
        cas = pyscf.mcscf.CASSCF(scf, num_orbitals,(num_elec_a,num_elec_b))
        
        # Compute exact energy
        exact_energy = cas.run().e_tot
        
        mo = cas.sort_mo(active_space, base=0)
        hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
        eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals)            
    
    
    
        
        open_shell = bool(meta['postprocessing_params']['open_shell'])
        spin_sq = int(meta['postprocessing_params']['spin_sq'])
        if spin_sq==spin:
            spin_sq = spin
     
        
    
        # Extract counts within post_processing loop
        if distributed:
            coefficients = meta['circuit_params']['coefficients']
            counts_compiled = {}
            # GMJ 11/5/25: This little hack ([0:len(counts)]) exists because we lost some metadata
            #              I reran some of the metadata genetion due to file loss
            
            for i, coeff in enumerate(coefficients[0:len(counts)]):
                for key, value in counts[i].items():
                    if key in counts_compiled.keys():
                        counts_compiled[key] += coeff*value
                    else:
                        counts_compiled[key] = coeff*value
            # bit_prob_full = []
            # for i in counts:
            #     bit_prob_full.append(counts_to_arrays(i))
            # bitstring_matrix_full,probs_arr_full = bit_prob_full[0]
    
            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts_compiled)
        else:
            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)
    
        rng = np.random.default_rng(12345)
        jax.config.update("jax_enable_x64", True)
    
        # tell JAX we are using CPU
        jax.config.update('jax_platform_name', 'gpu')
        # configure jax to use 64 bit mode        
        # SQD options
        energy_tol = 1e-3
        occupancies_tol = 1e-3
    
        # Eigenstate solver options
        # TODO: Double check this
        symmetrize_spin = not open_shell
        carryover_threshold = 1e-4
    
        # Pass options to the built-in eigensolver. If you just want to use the defaults,
        # you can omit this step, in which case you would not specify the sci_solver argument
        # in the call to diagonalize_fermionic_hamiltonian below.
        # TODO: Make sure mpi_opts are fine
        sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
    
        # List to capture intermediate results
        result_history = []
        def listify(item):
            if item is None: 
                return None
            else: 
                return item.tolist()
            
        def callback(results: list[SCIResult]):
            result_history.append([{'energy': res.energy, 
                                    'sci_state': {
                                        'amplitudes': res.sci_state.amplitudes.tolist(),
                                        'ci_strs_a': res.sci_state.ci_strs_a.tolist(),
                                        'ci_strs_b': res.sci_state.ci_strs_b.tolist(),
                                        'norb': res.sci_state.norb,
                                        'nelec': res.sci_state.nelec}, 
                                'orbital_occupancies': (res.orbital_occupancies[0].tolist(), res.orbital_occupancies[1].tolist()), 
                                'rdm1': listify(res.rdm1), 'rdm2': listify(res.rdm2)} for res in results])
            iteration = len(result_history)
            print(f"Iteration {iteration}")
            for i, result in enumerate(results):
                print(f"\tSubsample {i}")
                print(f"\t\tEnergy: {result.energy + nuclear_repulsion_energy}")
                print(
                    f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}"
                )
    
        bit_array = BitArray.from_bool_array(bitstring_matrix_full)
        # import math
        def occvec_to_bitstring(occvec):
            """
            Convert a 0/1 occupancy vector (length = norb) to a single integer bitstring.
            Bit i (1<<i) corresponds to orbital i (LSB = orbital 0).
            """
            bits = 0
            for i, occ in enumerate(occvec):
                if occ:
                    bits |= 1 << i
            return bits
        
        # build occupancy vectors as you already do
        VacA = np.zeros(num_orbitals, dtype=int)
        VacA[-num_elec_a:] = 1
        VacB = np.zeros(num_orbitals, dtype=int)
        VacB[-num_elec_b:] = 1
        
        # convert to integer CI strings (each as a 1-element array/list)
        VacA_bits = np.array([occvec_to_bitstring(VacA)], dtype=np.int64)
        VacB_bits = np.array([occvec_to_bitstring(VacB)], dtype=np.int64)
        
        # Or use plain Python lists (the function accepts list[int] too)
        VacA_list = [occvec_to_bitstring(VacA)]
        VacB_list = [occvec_to_bitstring(VacB)]
        
        # then call
        result = diagonalize_fermionic_hamiltonian(
            hcore,
            eri,
            bit_array,
            samples_per_batch=params['samples'],
            norb=num_orbitals,
            nelec=(num_elec_a, num_elec_b),
            num_batches=params['batches'],
            energy_tol=energy_tol,
            occupancies_tol=occupancies_tol,
            max_iterations=params['iterations'],
            sci_solver=sci_solver,
            symmetrize_spin=symmetrize_spin,
            carryover_threshold=carryover_threshold,
            callback=callback,
            initial_occupancies=(VacA, VacB),  # <- now integers, not 0/1 arrays
            seed=12345,
        )
    
        subspace_dimension = 0
        for item in result_history:
            for i, res in enumerate(item):
                temp_dimn = np.prod(np.array(res['sci_state']['amplitudes']).shape)
                if temp_dimn > subspace_dimension:
                    subspace_dimension = temp_dimn
                    
    
        # Now we must save these results
        db = Write_SQL()
        db.connect(self.db_path)
        
        pid = db.writeresultprocessed(jobid, 
                                      params['iterations'],
                                      params['batches'], 
                                      params['samples'], 
                                      params['davidson'],
                                      subspace_dimension)
        
        db.commit()
        db.disconnect()
        
        # Save final results
        try:
            with open(f'./results/results/{pid}_result.json', "w") as file:
                final_result = {'counts' : counts,
                        'results': result_history}
                
                json.dump(final_result, file)
        except Exception as e:
            print(f"ERROR WRITING TO JSON FILE: {e}")
            print("Returning pid, counts, results")
            return False
            return pid, counts, result
        return pid, result.energy + nuclear_repulsion_energy        


    def post_process(self, jobid, params,distributed=False, num_jobs=1):
        # default = {'iterations' : 10,   # Number of SQD iterations
        #            'batches' : 5,      # Number of batches
        #            'samples' : 20000,  # Number of samples per batch
        #            'davidson' : 200    # Maximum number of Davidson Cycles
        #            }
        # params = default.update(params)
        job_query = self.get_job(jobid)
        if job_query is False:
            print('Job Not Found')
            return False
        job_data, job_results, counts = job_query            

        
        # if counts is None:
        #     print("Couldn't retrieve counts")
        #     return False
    
        # Check if distributed job and find relevant path
        # distributed = job_data['distributed']
        
        # try:
        # Get Post Processing Parameters from intial circuit compiliation
        with open(f'./results/metadata/{jobid}_meta.json') as f:
            meta = json.load(f)
         


        num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
        num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
        hcore = np.array(meta['postprocessing_params']['hcore'])
        num_orbitals = hcore.shape[0]
        eri = np.array(meta['postprocessing_params']['eri'])
        open_shell = bool(meta['postprocessing_params']['open_shell'])
        spin_sq = int(meta['postprocessing_params']['spin_sq'])
        nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])

        # Extract counts within post_processing loop
        if distributed:
            coefficients = meta['circuit_params']['coefficients']
            counts_compiled = {}
            # GMJ 11/5/25: This little hack ([0:len(counts)]) exists because we lost some metadata
            #              I reran some of the metadata genetion due to file loss
            
            for i, coeff in enumerate(coefficients):
                for key, value in counts[i].items():
                    if key in counts_compiled.keys():
                        counts_compiled[key] += coeff*value
                    else:
                        counts_compiled[key] = coeff*value
            # bit_prob_full = []
            # for i in counts:
            #     bit_prob_full.append(counts_to_arrays(i))
            # bitstring_matrix_full,probs_arr_full = bit_prob_full[0]

            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts_compiled)
        else:
            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)

        rng = np.random.default_rng(12345)
        jax.config.update("jax_enable_x64", True)

        # tell JAX we are using CPU
        jax.config.update('jax_platform_name', 'gpu')
        # configure jax to use 64 bit mode        
        # SQD options
        energy_tol = 1e-3
        occupancies_tol = 1e-3

        # Eigenstate solver options
        # TODO: Double check this
        symmetrize_spin = not open_shell
        carryover_threshold = 1e-4

        # Pass options to the built-in eigensolver. If you just want to use the defaults,
        # you can omit this step, in which case you would not specify the sci_solver argument
        # in the call to diagonalize_fermionic_hamiltonian below.
        # TODO: Make sure mpi_opts are fine
        sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)

        # List to capture intermediate results
        result_history = []
        def listify(item):
            if item is None: 
                return None
            else: 
                return item.tolist()
            
        def callback(results: list[SCIResult]):
            result_history.append([{'energy': res.energy, 
                                    'sci_state': {
                                        'amplitudes': res.sci_state.amplitudes.tolist(),
                                        'ci_strs_a': res.sci_state.ci_strs_a.tolist(),
                                        'ci_strs_b': res.sci_state.ci_strs_b.tolist(),
                                        'norb': res.sci_state.norb,
                                        'nelec': res.sci_state.nelec}, 
                                'orbital_occupancies': (res.orbital_occupancies[0].tolist(), res.orbital_occupancies[1].tolist()), 
                                'rdm1': listify(res.rdm1), 'rdm2': listify(res.rdm2)} for res in results])
            iteration = len(result_history)
            print(f"Iteration {iteration}")
            for i, result in enumerate(results):
                print(f"\tSubsample {i}")
                print(f"\t\tEnergy: {result.energy + nuclear_repulsion_energy}")
                print(
                    f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}"
                )

        bit_array = BitArray.from_bool_array(bitstring_matrix_full)
        # import math
        result = diagonalize_fermionic_hamiltonian(
            hcore,
            eri,
            bit_array,
            samples_per_batch=params['samples'],
            norb=num_orbitals,
            nelec=(num_elec_a, num_elec_b), 
            num_batches=params['batches'],
            energy_tol=energy_tol,
            occupancies_tol=occupancies_tol,
            # max_dim=(math.comb(num_orbitals,num_elec_a),math.comb(num_orbitals,num_elec_b)),
            max_iterations=params['iterations'],
            sci_solver=sci_solver,
            symmetrize_spin=symmetrize_spin,
            carryover_threshold=carryover_threshold,
            callback=callback,
            seed=12345,
        )

        subspace_dimension = 0
        for item in result_history:
            for i, res in enumerate(item):
                temp_dimn = np.prod(np.array(res['sci_state']['amplitudes']).shape)
                if temp_dimn > subspace_dimension:
                    subspace_dimension = temp_dimn
                    

        # Now we must save these results
        db = Write_SQL()
        db.connect(self.db_path)
        
        pid = db.writeresultprocessed(jobid, 
                                      params['iterations'],
                                      params['batches'], 
                                      params['samples'], 
                                      params['davidson'],
                                      subspace_dimension)
        
        db.commit()
        db.disconnect()
        
        # Save final results
        try:
            with open(f'./results/results/{pid}_result.json', "w") as file:
                final_result = {'counts' : counts,
                        'results': result_history}
                
                json.dump(final_result, file)
        except Exception as e:
            print(f"ERROR WRITING TO JSON FILE: {e}")
            print("Returning pid, counts, results")
            return False
            return pid, counts, result
        return pid

    def post_process_dice(self, jobid, params,mpiprocess=None,temp_dir='./',clean_temp_dir=True):
        from qiskit_addon_dice_solver import solve_sci_batch

        
        job_query = self.get_job(jobid)
        if job_query is False:
            print('Job Not Found')
            return False
        job_data, job_results, counts = job_query

        	
        if counts is None:
            print("Couldn't retrieve counts")
            return False
    
        # Check if distributed job and find relevant path
        distributed = job_data['distributed']
        num_orbitals = job_data['active_space_upper'] - job_data['active_space_lower']
        
        # Get Post Processing Parameters from intial circuit compiliation
        with open(f'./results/metadata/{jobid}_meta.json') as f:
            meta = json.load(f)
        
        num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
        num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
        hcore = np.array(meta['postprocessing_params']['hcore'])
        eri = np.array(meta['postprocessing_params']['eri'])
        open_shell = bool(meta['postprocessing_params']['open_shell'])
        spin_sq = int(meta['postprocessing_params']['spin_sq'])
        nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])
        
        # Extract counts within post_processing loop
        if distributed:
            coefficients = meta['circuit_params']['coefficients']
            counts_compiled = {}
            for i, coeff in enumerate(coefficients):
                for key, value in counts[i].items():
                    if key in counts_compiled.keys():
                        counts_compiled[key] += coeff*value
                    else:
                        counts_compiled[key] = coeff*value
            # bit_prob_full = []
            # for i in counts:
            #     bit_prob_full.append(counts_to_arrays(i))
            # bitstring_matrix_full,probs_arr_full = bit_prob_full[0]

            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts_compiled)
        else:
            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)

        rng = np.random.default_rng(12345)
        jax.config.update("jax_enable_x64", True)

        # tell JAX we are using CPU
        jax.config.update('jax_platform_name', 'gpu')
        # configure jax to use 64 bit mode        
        # SQD options
        energy_tol = 1e-3
        occupancies_tol = 1e-3

        # Eigenstate solver options
        # TODO: Double check this
        symmetrize_spin = not open_shell
        carryover_threshold = 1e-4

        # Pass options to the built-in eigensolver. If you just want to use the defaults,
        # you can omit this step, in which case you would not specify the sci_solver argument
        # in the call to diagonalize_fermionic_hamiltonian below.
        # TODO: Make sure mpi_opts are fine
        # sci_solver = partial(solve_sci_batch, spin_sq=spin_sq)
        sci_solver = partial(solve_sci_batch, spin_sq=spin_sq, mpirun_options= ["-quiet", "-n", f"{mpiprocess}"],temp_dir=temp_dir,clean_temp_dir=clean_temp_dir)
        # List to capture intermediate results
        result_history = []
        def listify(item):
            if item is None: 
                return None
            else: 
                return item.tolist()
            
        def callback(results: list[SCIResult]):
            result_history.append([{'energy': res.energy, 
                                    'sci_state': {
                                        'amplitudes': res.sci_state.amplitudes.tolist(),
                                        'ci_strs_a': res.sci_state.ci_strs_a.tolist(),
                                        'ci_strs_b': res.sci_state.ci_strs_b.tolist(),
                                        'norb': res.sci_state.norb,
                                        'nelec': res.sci_state.nelec}, 
                                'orbital_occupancies': (res.orbital_occupancies[0].tolist(), res.orbital_occupancies[1].tolist()), 
                                'rdm1': listify(res.rdm1), 'rdm2': listify(res.rdm2)} for res in results])
            iteration = len(result_history)
            print(f"Iteration {iteration}")
            for i, result in enumerate(results):
                print(f"\tSubsample {i}")
                print(f"\t\tEnergy: {result.energy + nuclear_repulsion_energy}")
                print(
                    f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}"
                )

        bit_array = BitArray.from_bool_array(bitstring_matrix_full)
        
        result = diagonalize_fermionic_hamiltonian(
            hcore,
            eri,
            bit_array,
            samples_per_batch=params['samples'],
            norb=num_orbitals,
            nelec=(num_elec_a, num_elec_b), 
            num_batches=params['batches'],
            energy_tol=energy_tol,
            occupancies_tol=occupancies_tol,
            max_iterations=params['iterations'],
            sci_solver=sci_solver,
            symmetrize_spin=symmetrize_spin,
            carryover_threshold=carryover_threshold,
            callback=callback,
            seed=12345,
        )

        subspace_dimension = 0
        for item in result_history:
            for i, res in enumerate(item):
                temp_dimn = np.prod(np.array(res['sci_state']['amplitudes']).shape)
                if temp_dimn > subspace_dimension:
                    subspace_dimension = temp_dimn
                    print("GMJ dim",subspace_dimension)

        # Now we must save these results
        db = Write_SQL()
        db.connect(self.db_path)
        
        pid = db.writeresultprocessed(jobid, 
                                      params['iterations'],
                                      params['batches'], 
                                      params['samples'], 
                                      params['davidson'],
                                      subspace_dimension)
        
        db.commit()
        db.disconnect()
        
        # Save final results
        try:
            with open(f'./results/results/{pid}_result.json', "w") as file:
                final_result = {'counts' : counts,
                        'results': result_history}
                
                json.dump(final_result, file)
        except Exception as e:
            print(f"ERROR WRITING TO JSON FILE: {e}")
            print("Returning pid, counts, results")
            return False
            return pid, counts, result
        return pid

    def post_process_dice_old(self, jobid, params):
        job_query = self.get_job(jobid)
        if job_query is False:
            print('Job Not Found')
            return False
        job_data, job_results, counts = job_query

        if job_results is None:
            print("Couldn't retrieve results")
            return False
    
        # Check if distributed job and find relevant path
        distributed = job_data['distributed']

        if distributed:
            # TODO: Figure out how to combine bit arrays
            bit_array_a = job_results[0].data['observable_measurements']
            bit_array_b = job_results[0].data['observable_measurements']
        else:
            bit_array = job_results[0].data.meas
        
        # Get Post Processing Parameters from intial circuit compiliation
        with open(f'./results/metadata/{jobid}_meta.json') as f:
            meta = json.load(f)
        num_elec_a = int(np.array(meta['postprocessing_params']['num_elec_a']))
        num_elec_b = int(np.array(meta['postprocessing_params']['num_elec_b']))
        hcore = np.array(meta['postprocessing_params']['hcore'])
        eri = np.array(meta['postprocessing_params']['eri'])
        open_shell = bool(meta['postprocessing_params']['open_shell'])
        spin_sq = int(meta['postprocessing_params']['spin_sq'])
        nuclear_repulsion_energy = float(meta['postprocessing_params']['nuclear_repulsion_energy'])
        if 'num_orbitals' in meta['postprocessing_params'].keys():
            num_orbitals = int(meta['postprocessing_params']['num_orbitals'])
        else:
            db = Write_SQL()
            db.connect(self.db_path)
            res = db.raw_sql_query(f"SELECT m.name, basis, entry, file FROM Job, MoleculeBasis mb, Molecule m WHERE job = '{jobid}' and mid=molecule and m.name = mb.name;", 1)
            db.disconnect()

            df = pd.read_excel(res[3])
            active_space = eval(df.iloc[int(res[2])]['active_space'])

            num_orbitals = len(active_space)

        rng = np.random.default_rng(12345)
        # List to capture intermediate results
        e_hist = []
        s_hist = []
        occupancy_hist = []

        def callback(results: list[SCIResult]):
            e_hist.append([result.energy + nuclear_repulsion_energy for result in results])
            occupancy_hist.append([result.orbital_occupancies for result in results])
            # TODO: Figure out how to get spin from SCIResult
            s_tmp = 0
            s_hist.append(s_tmp)
            iteration = len(e_hist)
            print(f"Iteration {iteration}")
            for i, result in enumerate(results):
                print(f"\tSubsample {i}")
                print(f"\t\tEnergy: {result.energy + nuclear_repulsion_energy}")
                print(f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}")

        energy_tol = 1e-3
        occupancies_tol = 1e-3
        carryover_threshold = 1e-4

        jax.config.update("jax_enable_x64", True)
        
        # tell JAX we are using CPU
        jax.config.update('jax_platform_name', 'gpu')
        # configure jax to use 64 bit mode
        try:
            result = diagonalize_fermionic_hamiltonian(
                hcore,
                eri,
                bit_array,
                norb=num_orbitals,
                nelec=(num_elec_a, num_elec_b),
                num_batches=params['batches'],
                energy_tol=energy_tol,
                occupancies_tol=occupancies_tol,
                sci_solver=solve_sci_batch,
                symmetrize_spin=False,
                callback=callback,
                seed=rng,
                samples_per_batch=params['samples'],
                max_iterations=params['iterations'],
                carryover_threshold=carryover_threshold,
            )

        except Exception as e:
            raise Exception("Invalid results from noisy data. Try using more shots")
            
        finally:
            pass

        # Now we must save these results
        db = Write_SQL()
        db.connect(self.db_path)
        
        pid = db.writeresultprocessed(jobid, 
                                      params['iterations'],
                                      params['batches'], 
                                      params['samples'], 
                                      params['davidson'])
        
        occupancy_hist = [[tuple([o.tolist() for o in oc]) for oc in occ] for occ in occupancy_hist]
        if type(e_hist) != list:
            e_hist = e_hist.tolist()
        if type(s_hist) != list:
            s_hist = s_hist.tolist()

        # Save final results
        with open(f'./results/results/{pid}_result.json', "w") as file:
            final_result = {'counts' : counts,
                      'e_hist' : e_hist,
                      's_hist' : s_hist,
                      'occupancy_hist' : occupancy_hist}
            
            json.dump(final_result, file)
        db.commit()
        db.disconnect()
        
        return pid

    def post_process_from_file(self, jobid, path):
        with open(path, "r") as f:
            experiment_data = json.load(f)
        
        pid = []
        for e in experiment_data:
            pid.append(self.post_process(jobid, e))

        return pid

    def get_post_process(self, pid):
        if isinstance(pid, list) or isinstance(pid, np.ndarray):
            raw_result_dict = {}
            for p in pid:
                try:
                    raw_result_dict[p] = self.get_post_process(p)

                except Exception as e:
                    print(f'There was an issue with pid: {p}')
                    print(e)
                    print('Continuing to next jobid.')

            return raw_result_dict
        
        db = Write_SQL()
        db.connect(self.db_path)
        
        pid_data = db.raw_sql_query(f"SELECT * FROM ProcessedResult WHERE pid = '{pid}';")

        # jobid = pid_data[1]

        # distributed = db.raw_sql_query(f"SELECT distributed FROM Job WHERE job='{jobid}';")

        db.disconnect()
        
        
        with open(f'./results/results/{pid}_result.json', "r") as file:
            results = json.load(file)
            
        return pid_data, results

class ExperimentVisualizer:
    def __init__(self):
        pass
    
    def plot_energies(self, df1, df2=None, itter=1, res=True, classical=None,
                      name='Molecule'):
        w, h = 12, 9
        
        fig = plt.figure(figsize=(w,h))
        gs = gridspec.GridSpec(ncols=w, nrows=h, figure=fig, hspace=1)
        
        if classical is None:
            casscf = 0
            
        else:
            casscf = classical
        
        # Ugly need to refactor
        if res and (df2 is not None):
            main_fig = fig.add_subplot(gs[:5,:])
            res_fig = fig.add_subplot(gs[5:7,:])
            dif_fig = fig.add_subplot(gs[7:,:])
            dif_fig.grid('on')
            res_fig.grid('on')
            res_fig.ticklabel_format(useOffset=False)
            
            dif_fig.set_xlabel("L", fontsize=14)
            res_fig.set_ylabel(r"$E-E_{\text{CASSCF}}$ [$E_h$]", fontsize=14)
            res_fig.legend(loc='upper right')
            
            dif_fig.set_ylabel(r"$E_{\text{Single}}-E_{\text{LO}}$ [$E_h$]", fontsize=14)
            dif_fig.ticklabel_format(useOffset=False)
        
        elif res and (df2 is None):
            main_fig = fig.add_subplot(gs[:7,:])
            res_fig = fig.add_subplot(gs[7:,:])
            res_fig.grid('on')
            res_fig.ticklabel_format(useOffset=False)
            
            res_fig.set_ylabel(r"$E-E_{\text{CASSCF}}$ [$E_h$]", fontsize=14)
            res_fig.legend(loc='upper right')
            
        elif (df2 is not None) and not res:
            main_fig = fig.add_subplot(gs[:7,:])
            dif_fig = fig.add_subplot(gs[7:,:])
            dif_fig.grid('on')
            
            dif_fig.set_xlabel("L", fontsize=14)            
            dif_fig.set_ylabel(r"$E_{\text{Single}}-E_{\text{LO}}$ [$E_h$]", fontsize=14)
            dif_fig.ticklabel_format(useOffset=False)
            
        else:
            main_fig = fig.add_subplot(gs[:,:])
        
        
        main_fig.set_title(f"Approximated Ground State Energy vs Circuit Depth\n {name}",
                           fontsize=18)
        main_fig.set_ylabel(r"$E$ [$E_h$]", fontsize=14)
        main_fig.axhline(casscf, ls='--', color='xkcd:black', label='CASSCF')
        main_fig.ticklabel_format(useOffset=False)
        main_fig.legend(loc='upper right')
        main_fig.grid('on')
        
        if isinstance(df1, pd.DataFrame):
            vals1 = df1[df1['iteration_num'] == itter]
            
            energy1 = vals1['energy'].to_numpy()
            layers1 = vals1['layers'].to_numpy()
        else:
            energy1 = df1
            layers1 = np.array(list(range(1, len(energy1)+1)))
    
        if res:
            res1 = []
            for e in energy1:
                res1.append(e - casscf)
                
            res_fig.plot(layers1, res1, '-o', ls='--', label='Single QPU', 
                         color='xkcd:scarlet')
        
        main_fig.plot(layers1, energy1, '-o', label='Single QPU', 
                color='xkcd:scarlet')
    
    
        if (df2 is not None):
            if isinstance(df1, pd.DataFrame):
                vals2 = df2[df2['iteration_num'] == itter]
                
                energy2 = vals2['energy'].to_numpy()
                layers2 = vals2['layers'].to_numpy()
            else:
                energy2 = df2
                layers2 = np.array(list(range(1, len(energy2)+1)))
        
                
            main_fig.plot(layers2, energy2, '-o', label='Local Operations', 
                    color='xkcd:reddish orange')

            if (df2 is not None):
                res_del = np.array([s-l for s,l in zip(energy1, energy2)])
        
                dif_fig.plot(layers1, res_del, '-o', ls='-.', label='Difference',
                             color='xkcd:lavender')
                
            if res:
                for e in energy1:
                    res1.append(e - casscf)
                    
                res_fig.plot(layers2, energy2, '-o', ls='--', label='Local Operations',
                             color='xkcd:reddish orange')

    def plot_energy_difference(self, dbname, group='diatomics', basis='STO-3G', layers=5, ordering=None, title='Diatomics Energy Difference Between LO and Single QPU - STO-3G', mapping = {'BB': 'B2', 'BeBe': 'Be2', 'CC': 'C2', 'HLi': 'LiH', 'HN': 'NH', 'HO': 'OH', 'LiLi': 'Li2', 'NN': 'N2', 'FF': 'F2', 'OO': 'O2'}):
        writer = Write_SQL()
        writer.connect(dbname)
        
        groupmapping = {
            'diatomics': 'updated_diatomics_parameters.xlsx',
            'hydrogen chains': 'h2n_parameters.xlsx'
        }

        infodict = {}
        mols = [item[0] for item in writer.raw_sql_query(f"SELECT distinct name FROM molecule WHERE file='{groupmapping[group]}';")]

        for m in mols:
            res = writer.raw_sql_query(f"SELECT pid, name, basis, layers, device, layout, distributed FROM moleculebasis, job, processedresult p WHERE mid=molecule and name='{m}' and basis ='{basis}' and layers = {layers} and job.job=p.job;")
            infodict[m] = res

        writer.disconnect()

        temp = {}
        for m in mols:
            temp[m] = [None, None]
            for item in infodict[m]:
                try: 
                    with open(f'./results/results/{item[0]}_result.json', 'r') as f:
                        data = json.load(f)
                    temp[m][item[-1]] = float(np.average(data['e_hist'][-1]))
                except Exception as e:
                    print(f"Error: {e}")

        energydict = {}
        for item in temp.keys():
            single = temp[item][0]
            dist = temp[item][1]
            if single is not None and dist is not None:
                energydict[item] = [single, dist]
            else:
                print(f"Molecule {item} missing energy value(s). Removing from plot.")
        
        for item in mapping.keys():
            if item in energydict.keys():
                energydict[mapping[item]] = energydict.pop(item)

        molecule_names = list(energydict.keys())
        energies_method1 = [energydict[mol][0] for mol in molecule_names]
        energies_method2 = [energydict[mol][1] for mol in molecule_names]

        # Sort by method1 energy descending
        if ordering is not None:
            ind = [molecule_names.index(s) for s in ordering]
            energies_method1 = [energies_method1[i] for i in ind]
            energies_method2 = [energies_method2[i] for i in ind]
            molecule_names = [molecule_names[i] for i in ind]

        # Compute differences
        energy_diff = [np.log10(np.abs(m2 - m1)) for m1, m2 in zip(energies_method1, energies_method2)]

        x = np.arange(len(molecule_names))
        width = 0.35

        # Create two vertically stacked subplots
        plt.plot()

        # Energy difference as scatter plot
        plt.axhline(0, color='black', linewidth=0.8, linestyle='--')
        plt.bar(x, energy_diff)
        plt.ylabel(r'$\log_{10}(|\Delta$Energy$|)$')
        plt.xticks(x, molecule_names, rotation=45, ha='right')
        plt.title(title)

        plt.tight_layout()
        plt.show()


def arrays_to_bit_array(bitstrings: np.ndarray, probs: np.ndarray) -> BitArray:
    """Reconstruct a BitArray from a bitstring matrix and a probability array.

    Args:
        bitstrings: A 2D boolean array where each row is a bitstring.
        probs: A 1D array of probabilities corresponding to each bitstring.

    Returns:
        A BitArray object.
    """
    num_shots = int(np.round(probs.sum() * len(probs) / np.sum(probs ** 2)))  # total samples
    counts = np.round(probs * num_shots).astype(int)

    # Repeat each bitstring according to its count
    samples = np.repeat(bitstrings, counts, axis=0)

    # Sanity check and possibly trim if overshoot
    samples = samples[:num_shots]

    # Convert to packed bits
    packed = np.packbits(samples.astype(np.uint8), axis=-1)

    # Create the BitArray (assuming it has fields `array`, `num_bits`, and `num_shots`)
    bit_array = BitArray()
    bit_array.array = packed
    bit_array.num_bits = bitstrings.shape[1]
    bit_array.num_shots = num_shots

    return bit_array


if __name__ == '__main__':
    pass
    # populate_db('akr.db')
    # send_job('benzene', 'STO-6G', layers=1, shots=10000, distributed=False,
    #          device='fake')
