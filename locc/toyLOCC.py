#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 30 13:24:43 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, \
    transpile
from qiskit_ibm_runtime import QiskitRuntimeService, Session, \
    SamplerV2 as Sampler, EstimatorV2 as Estimator, Batch
from qiskit.visualization import plot_histogram
from qiskit_ibm_runtime.fake_provider import FakeQuebec
from qiskit_aer import AerSimulator
from qiskit.circuit.classical import expr
from qiskit.primitives import StatevectorSampler
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit.quantum_info import Statevector

# Tuning Parameters
BW = False
REAL = False
NUM_SHOTS = 5000

if BW:
    STYLE= 'bw'
else:
    STYLE= 'iqp-dark'

SERVICE = QiskitRuntimeService() 
   
if REAL:
    BACKEND = SERVICE.least_busy(operational=True, simulator=False)
    # BACKEND = SERVICE.backend('ibm_brisbane')

else:
    #BACKEND = SERVICE.least_busy(operational=True, simulator=False)
    #BACKEND = AerSimulator.from_backend(BACKEND)            
    # target = backend.target
    BACKEND = FakeQuebec()

BACKEND_SV = AerSimulator(method="statevector")

# GMJ 5/6/25: Check target vs backend for the pass manager
SAMPLER = Sampler(mode=BACKEND)
SAMPLER_SV = Sampler(mode=BACKEND_SV)
PM = generate_preset_pass_manager(optimization_level=3, backend=BACKEND)
PM_SV = generate_preset_pass_manager(optimization_level=3, backend=BACKEND_SV)
# PM = generate_preset_pass_manager(optimization_level=1)


def tUnn(theta, show=False):
    qubits = (QuantumRegister(1, name=r'q_0'), 
              QuantumRegister(1, name=r'q_a'),
              QuantumRegister(1, name=r'q_b'), 
              QuantumRegister(1, name=r'q_1'))
    
    clbits = (ClassicalRegister(1, name=r'c_0'),
              ClassicalRegister(1, name=r'c_a'),
              ClassicalRegister(1, name=r'c_1'),
              ClassicalRegister(1, name=r'c_b'),)
    
    # qubits = (QuantumRegister(2, name=r'qc'), 
    #           QuantumRegister(2, name=r'qa'))
    
    # clbits = (ClassicalRegister(2, name=r'cc'),
    #           ClassicalRegister(2, name=r'ca'),)
    
    circuit = QuantumCircuit(*qubits, *clbits)
    
    q0, qa, qb, q1 = qubits
    c0, ca, c1, cb = clbits

    # qcom, qanc = qubits
    # ccom, canc = clbits
    
    # q0, q1 = qcom[0], qcom[1]
    # qa, qb = qanc[0], qanc[1]
    # c0, c1 = ccom[0], ccom[1]
    # ca, cb = canc[0], canc[1]
    
    # Create entangled pair
    circuit.h(qa)
    circuit.cx(qa, qb)
    
    # Protocol
    circuit.cx(q0, qa)
    circuit.measure(qa, ca)
    
    # circuit.draw('mpl', style=STYLE)
    # plt.show()
    # input()
    
    with circuit.if_test(expr.equal(ca, 1)):
        circuit.x(qb)
        
    circuit.rzz(theta, qb, q1)
    circuit.h(qb)
    circuit.measure(qb, cb)
    
    with circuit.if_test(expr.equal(cb, 1)):
        circuit.z(q0)
    
    # Unn final bit
    circuit.rz(-theta, q0)
    circuit.rz(-theta, q1)
    
    circuit.measure(q0, c0)
    circuit.measure(q1, c1)
    
    if show:    
        circuit.draw('mpl', style=STYLE)
        plt.show()

    return circuit


def dUnn(theta, show=False):
    qubits = (QuantumRegister(1, name=r'q_0'), 
              QuantumRegister(1, name=r'q_a'),
              QuantumRegister(1, name=r'q_b'), 
              QuantumRegister(1, name=r'q_1'))
    
    clbits = (ClassicalRegister(1, name=r'c_0'),
              ClassicalRegister(1, name=r'c_a'),
              ClassicalRegister(1, name=r'c_1'),
              ClassicalRegister(1, name=r'c_b'),)
    
    circuit = QuantumCircuit(*qubits, *clbits)
    
    q0, qa, qb, q1 = qubits
    c0, ca, c1, cb = clbits
    
    # Create entangled pair
    circuit.h(qa)
    circuit.cx(qa, qb)
    
    # Protocol
    circuit.h(qa)
    circuit.sdg(qb)
    circuit.h(qb)
    
    circuit.cx(q0, qa)
    circuit.cx(q1, qb)
    
    circuit.measure(qa, ca)
    circuit.measure(qb, cb)

    with circuit.if_test(expr.equal(expr.bit_xor(ca, cb), 1)):
        circuit.z(q0)
        circuit.z(q1)
    
    # Unn final bit
    circuit.rz(-theta, q0)
    circuit.rz(-theta, q1)
    
    circuit.measure(q0, c0)
    circuit.measure(q1, c1)
    
    if show:    
        circuit.draw('mpl', style=STYLE)
        plt.show()

    return circuit


# def Unn(theta, show=False):
#     qubits = (QuantumRegister(1, name=r'q_0'), 
#               QuantumRegister(1, name=r'q_1'))
    
    
#     clbits = (ClassicalRegister(1, name=r'c_0'),
#               ClassicalRegister(1, name=r'c_1'),)
    
#     circuit = QuantumCircuit(*qubits, *clbits) 
#     q0, q1 = qubits
#     c0, c1 = clbits

#     circuit.rzz(theta, q0, q1)
    
#     circuit.rz(-theta, q0)
#     circuit.rz(-theta, q1)
    
#     circuit.measure(q0, c0)
#     circuit.measure(q1, c1)
    
#     if show:
#         circuit.draw('mpl', style=STYLE)
#         plt.show()

#     return circuit


def Unn(phi, show=False):
    qubits = (QuantumRegister(1, name=r'q_0'), 
              QuantumRegister(1, name=r'q_1'))
    
    
    clbits = (ClassicalRegister(1, name=r'c_0'),
              ClassicalRegister(1, name=r'c_1'),)
    
    circuit = QuantumCircuit(*qubits, *clbits) 
    q0, q1 = qubits
    c0, c1 = clbits

    circuit.rzz(phi/2, q0, q1)
    
    circuit.rz(-phi/2, q0)
    circuit.rz(-phi/2, q1)
    
    circuit.measure(q0, c0)
    circuit.measure(q1, c1)
    
    if show:
        circuit.draw('mpl', style=STYLE)
        plt.show()

    return circuit


def benchmark(alg_a, alg_b, rot_params, plot=False):
    lw_bound, up_bound, rng_num = rot_params
    
    lw_bound = np.deg2rad(lw_bound)
    up_bound = np.deg2rad(up_bound)
    phi_rng = np.linspace(lw_bound, up_bound, rng_num)
    
    theta_rng = phi_rng/2
    
    df_err = pd.DataFrame.from_dict({'theta':[],
                                     'c_0':[],
                                     'c_1':[]})            

    for theta in theta_rng:    
        theta_show = np.round(np.rad2deg(theta), decimals=2)
        
        print(f'Running {theta_show}')
        
        circuit_a = alg_a(theta)
        circuit_b = alg_b(theta)
        
        t_circuit_a = PM.run(circuit_a)
        t_circuit_b = PM.run(circuit_b)
        
        
        job_a = SAMPLER.run([t_circuit_a], shots=NUM_SHOTS)
        job_b = SAMPLER.run([t_circuit_b], shots=NUM_SHOTS)
            
        counts_a = job_a.result()[0].data
        counts_b = job_b.result()[0].data

        counts_a_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts_a.items()}).reset_index()
        counts_a_melt = counts_a_df.melt(
            id_vars=['index'], value_vars=['c_0','c_1'])
    
    
        counts_b_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts_b.items()}).reset_index()
        counts_b_melt = counts_b_df.melt(
            id_vars=['index'], value_vars=['c_0','c_1'])
        
        if plot:
            sns.barplot(counts_a_melt, x='variable',y='value',hue='index')
            plt.title(r'Standard $R_{zz}'+fr'(\theta={theta_show}^\circ)$')
            plt.show()
            plt.close()
            
            sns.barplot(counts_b_melt, x='variable',y='value',hue='index')
            plt.title(r'Distributed $R_{zz}'+fr'(\theta={theta_show}^\circ)$')
            plt.show()
            plt.close()
        
        c0_err = 100*np.abs(counts_a_df['c_0'].loc[0] \
                        - counts_b_df['c_0'].loc[0])/NUM_SHOTS
        
        c1_err = 100*np.abs(counts_a_df['c_1'].loc[0] \
                        - counts_b_df['c_1'].loc[0])/NUM_SHOTS
            
        new_row = pd.DataFrame({"theta": [theta], 
                                "c_0": [c0_err],
                                "c_1": [c1_err]})
            
        df_err = pd.concat([df_err, new_row], ignore_index=True)

    # theta_deg = np.rad2deg(theta_rng)
    phi_deg = np.rad2deg(phi_rng)
    
    c0_err = df_err['c_0'].to_numpy()
    c1_err = df_err['c_1'].to_numpy()


    if not BW:
        color1 = 'xkcd:sage'
        color2 = 'xkcd:pastel purple'
        
    else:
        color1 = 'xkcd:black'
        color2 = 'xkcd:black'
        
    fig, ax = plt.subplots(figsize=(12,6))
    
    ax.scatter(phi_deg, c0_err, color=color1, label='$q_0$ Error',
               alpha=0.7, marker='+')
    ax.scatter(phi_deg, c1_err, color=color2, label='$q_1$ Error',
               marker='x',alpha=0.7)
    ax.plot(phi_deg, c0_err, color=color1, ls=':', alpha=0.7)
    ax.plot(phi_deg, c1_err, color=color2, ls='-.', alpha=0.7)
    
    ax.grid('on')
    ax.set_xticks([10, 20, 30, 40, 50, 60, 70, 80, 90, \
                   100, 110, 120, 130, 140, 150, 160, 170, 180])
    ax.set_yticks([10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
    ax.legend(loc='upper left', fontsize=15)
    ax.set_xlabel(r'$\varphi^\circ$')
    ax.set_ylabel('Error Rate (%)')
    plt.title(r'Distrubuted $U_{nn}(\varphi)$ Gate Error Over Rotation Angle')
    plt.show()
    plt.close()


def benchmark_sv(alg_a, alg_b, rot_params, plot=False, jobid=None):
    lw_bound, up_bound, rng_num = rot_params
    
    lw_bound = np.deg2rad(lw_bound)
    up_bound = np.deg2rad(up_bound)
    phi_rng = np.linspace(lw_bound, up_bound, rng_num)
    
    theta_rng = phi_rng/2
    
    df_err = pd.DataFrame.from_dict({'theta':[],
                                     'c_0':[],
                                     'c_1':[]})            

    circuit_a = []
    circuit_b = []
    for theta in theta_rng:    
        circ_a = alg_a(theta)
        circ_b = alg_b(theta)
        
        t_circuit_a = PM.run(circ_a)
        t_circuit_b = PM_SV.run(circ_b)
        
        circuit_a.append(t_circuit_a)
        circuit_b.append(t_circuit_b)
    print(f'Test Angles {np.round(np.rad2deg(theta_rng), decimals=2)}')
    print('Sending Jobs\n...')
    
    job_b = SAMPLER_SV.run(circuit_b, shots=NUM_SHOTS)
    
    if jobid == None:
        job_a = SAMPLER.run(circuit_a, shots=NUM_SHOTS)
    
    else:
        job_a = SERVICE.job(jobid)

    c0_err = []
    c1_err = []
    

    for counts_a, counts_b in zip(job_a.result(), job_b.result()):    
        counts_a = counts_a.data
        counts_b = counts_b.data
        
        counts_a_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts_a.items()}).reset_index()
        # counts_a_melt = counts_a_df.melt(
        #     id_vars=['index'], value_vars=['c_0','c_1'])
    
    
        counts_b_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts_b.items()}).reset_index()
        # counts_b_melt = counts_b_df.melt(
        #     id_vars=['index'], value_vars=['c_0','c_1'])
        
        c0_err = 100*np.abs(counts_a_df['c_0'].loc[0] \
                        - counts_b_df['c_0'].loc[0])/NUM_SHOTS
        
        c1_err = 100*np.abs(counts_a_df['c_1'].loc[0] \
                        - counts_b_df['c_1'].loc[0])/NUM_SHOTS
            
        new_row = pd.DataFrame({"theta": [theta], 
                                "c_0": [c0_err],
                                "c_1": [c1_err]})
            
        df_err = pd.concat([df_err, new_row], ignore_index=True)

    print('Jobs Complete')
    
    phi_deg = np.rad2deg(phi_rng)
    
    c0_err = df_err['c_0'].to_numpy()
    c1_err = df_err['c_1'].to_numpy()


    if not BW:
        color1 = 'xkcd:sage'
        color2 = 'xkcd:pastel purple'
        
    else:
        color1 = 'xkcd:black'
        color2 = 'xkcd:black'
        
    fig, ax = plt.subplots(figsize=(12,6))
    
    ax.scatter(phi_deg, c0_err, color=color1, label='$q_0$ Error',
               alpha=0.7, marker='+')
    ax.scatter(phi_deg, c1_err, color=color2, label='$q_1$ Error',
               marker='x',alpha=0.7)
    ax.plot(phi_deg, c0_err, color=color1, ls=':', alpha=0.7)
    ax.plot(phi_deg, c1_err, color=color2, ls='-.', alpha=0.7)
    
    ax.grid('on')
    ax.set_xticks([10, 20, 30, 40, 50, 60, 70, 80, 90, \
                   100, 110, 120, 130, 140, 150, 160, 170, 180])
    ax.set_yticks([10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
    ax.legend(loc='upper left', fontsize=15)
    ax.set_xlabel(r'$\varphi^\circ$')
    ax.set_ylabel('Error Rate (%)')
    plt.title(r'Distrubuted $U_{nn}(\varphi)$ Gate Error Over Rotation Angle')
    plt.show()
    plt.close()

def plot_distribution(alg, rot_params, sv=False, jobid=None, plot=False):
    lw_bound, up_bound, rng_num = rot_params
    
    lw_bound = np.deg2rad(lw_bound)
    up_bound = np.deg2rad(up_bound)
    phi_rng = np.linspace(lw_bound, up_bound, rng_num)
    
    #theta_rng = phi_rng/2
    
    df = pd.DataFrame.from_dict({'theta':[],
                                 'n':[],})

    circuit = []
    for phi in phi_rng:
        circ = alg(phi)
        
        if sv:      
            t_circuit = PM_SV.run(circ)
        else:
            t_circuit = PM.run(circ)
            
        circuit.append(t_circuit)
        
    if sv: 
        job = SAMPLER_SV.run(circuit, shots=NUM_SHOTS)
    else:
        job = SAMPLER.run(circuit, shots=NUM_SHOTS)
    
    for counts in job.result():    
        counts = counts.data
        counts_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts.items()}).reset_index()
        N = NUM_SHOTS/(counts_df['c_0']+counts_df['c_1'])
        new_row = pd.DataFrame({"phi": [phi], 
                                "n": [N],})
        
        counts_melt = counts_df.melt(
            id_vars=['index'], value_vars=['c_0','c_1'])
        
        if plot:
            sns.barplot(counts_melt, x='variable',y='value',hue='index')
            plt.title(r'Standard $U_{nn}$')
            plt.show()
            plt.close()
        
        df = pd.concat([df, new_row], ignore_index=True)
        
    if not BW:
        color1 = 'xkcd:sage'
        color2 = 'xkcd:pastel purple'
        
    else:
        color1 = 'xkcd:black'
        color2 = 'xkcd:black'
    
    phi_deg = np.rad2deg(phi_rng)
    N = df['n'].to_numpy()
    
    fig, ax = plt.subplots(figsize=(12,6))
    
    # ax.scatter(phi_deg, N, color=color1, label='$q_0$ Error',
    #            alpha=0.7, marker='+')
    ax.plot(phi_deg, N, color=color1, ls=':', alpha=0.7)
    ax.grid('on')
    ax.set_xticks([10, 20, 30, 40, 50, 60, 70, 80, 90, \
                   100, 110, 120, 130, 140, 150, 160, 170, 180])
    ax.set_yticks([0, 0.5, 1])
    ax.legend(loc='upper left', fontsize=15)
    ax.set_xlabel(r'$\varphi^\circ$')
    ax.set_ylabel('State')
    plt.title(r'Distrubuted $U_{nn}(\varphi)$ Gate Error Over Rotation Angle')
    plt.show()
    plt.close()
    
if __name__ == '__main__':
    #params = (0, 180, 180)
    #jobid = None
    # params = (0, 180, 20)
    
    # tUnn(theta=np.pi/4, show=True)
    # benchmark(Unn, tUnn, params)
    tUnn(np.pi/2, show=True)
    #dUnn(np.pi/2, show=True)
    #input()
    # plot_distribution(Unn, params, sv=True, plot=True)
    #benchmark_sv(tUnn, Unn, params, jobid=jobid)
    
    
    
