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
    SamplerV2 as Sampler, EstimatorV2 as Estimator
from qiskit.visualization import plot_histogram
from qiskit_ibm_runtime.fake_provider import FakeQuebec
# from qiskit_aer import AerSimulator
from qiskit.circuit.classical import expr
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager


# Style paramters
BW = True

if BW:
    STYLE= 'bw' # 'bw'
else:
    STYLE= 'iqp-dark'
    
QUBITS = (QuantumRegister(1, name=r'q_{0}'), QuantumRegister(1, name=r'q_{a}'),
    QuantumRegister(1, name=r'q_{b}'), QuantumRegister(1, name=r'q_{1}'))

CLBITS = ClassicalRegister(2, name='c')
CIRCUIT = QuantumCircuit(*QUBITS, CLBITS)


NUM_SHOTS = 100


def dUnn(phi, target, entagled):
    
    return NotImplemented

def dRzz(theta, show=False):
    QUBITS = (QuantumRegister(1, name=r'q_0'), 
              QuantumRegister(1, name=r'q_a'),
              QuantumRegister(1, name=r'q_b'), 
              QuantumRegister(1, name=r'q_1'))
    
    CLBITS = (ClassicalRegister(1, name=r'c_0'),
              ClassicalRegister(1, name=r'c_a'),
              ClassicalRegister(1, name=r'c_1'),
              ClassicalRegister(1, name=r'c_b'),)
    
    CIRCUIT = QuantumCircuit(*QUBITS, *CLBITS)
    
    q0, qa, qb, q1 = QUBITS
    c0, ca, c1, cb = CLBITS
    
    CIRCUIT.h(qa)
    CIRCUIT.cx(qa, qb)
    
    # phi = np.pi/2
    # theta = phi/2
    
    CIRCUIT.h(qa)
    CIRCUIT.sdg(qb)
    CIRCUIT.h(qb)
    
    CIRCUIT.cx(q0, qa)
    CIRCUIT.cx(q1, qb)
    
    CIRCUIT.measure(qa, ca)
    CIRCUIT.measure(qb, cb)
    
    # with CIRCUIT.if_test((ca, 1)):
    #     CIRCUIT.z(q0)
    
    # with CIRCUIT.if_test((cb, 1)):
    #     CIRCUIT.z(q1)

    with CIRCUIT.if_test(expr.equal(expr.bit_xor(ca, cb), 1)):
        CIRCUIT.z(q0)
        CIRCUIT.z(q1)
    
    CIRCUIT.rz(theta, q0)
    CIRCUIT.rz(theta, q1)
    
    CIRCUIT.measure(q0, c0)
    CIRCUIT.measure(q1, c1)
    
    if show:    
        CIRCUIT.draw('mpl', style=STYLE)
        plt.show()

    return CIRCUIT, c0, c1

def Rzz(theta, show=False):
    QUBITS = (QuantumRegister(1, name=r'q_0'), 
              QuantumRegister(1, name=r'q_1'))
    
    
    CLBITS = (ClassicalRegister(1, name=r'c_0'),
              ClassicalRegister(1, name=r'c_1'),)
    
    CIRCUIT = QuantumCircuit(*QUBITS, *CLBITS)
    #CIRCUIT = QuantumCircuit(*QUBITS)    
    q0, q1 = QUBITS
    c0, c1 = CLBITS

    CIRCUIT.rzz(theta, q0, q1)
    
    CIRCUIT.rz(theta, q0)
    CIRCUIT.rz(theta, q1)
    
    # CIRCUIT.measure_all()
    
    CIRCUIT.measure(q0, c0)
    CIRCUIT.measure(q1, c1)
    
    if show:
        CIRCUIT.draw('mpl', style=STYLE)
        plt.show()

    return CIRCUIT, c0, c1

if __name__ == '__main__':
    
    phi = np.pi/2
    theta = phi/2
    
    rng_num = 100
    
    lw_bound = np.deg2rad(56)
    up_bound = np.deg2rad(58)
    
    theta_rng = np.linspace(lw_bound, up_bound, rng_num)
    
    df_err = pd.DataFrame.from_dict({'theta':[],
                                     'c_0':[],
                                     'c_1':[]})
    
    plot = False
    for theta in theta_rng:    
        theta_show = np.round(np.rad2deg(theta), decimals=2)
        
        print(f'Running {theta_show}')
        
        circuit, c0, c1 = Rzz(theta, show=False)
        circuit_d, c0d, c1d = dRzz(theta, show=False)

        backend = FakeQuebec()
        
        pm = generate_preset_pass_manager(optimization_level=1, backend=backend)
        t_circuit = pm.run(circuit)
        t_circuit_d = pm.run(circuit_d)
        
        service = QiskitRuntimeService()
        sampler = Sampler(mode=backend)
        
        job = sampler.run([t_circuit], shots=NUM_SHOTS)
        job_d = sampler.run([t_circuit_d], shots=NUM_SHOTS)
        
        pub_result = job.result()[0]
        pub_result_d = job_d.result()[0]
        
        
        counts = pub_result.data
        counts_d = pub_result_d.data

        counts_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts.items()}).reset_index()
        counts_melt = counts_df.melt(
            id_vars=['index'], value_vars=['c_0','c_1'])
    
    
        df_d = pd.DataFrame
    
        counts_d_df = pd.DataFrame.from_dict(
            {k:v.get_counts() for k,v in counts_d.items()}).reset_index()
        counts_d_melt = counts_df.melt(
            id_vars=['index'], value_vars=['c_0','c_1'])
        
        if plot:
            zz = 'zz'
            
            sns.barplot(counts_melt, x='variable',y='value',hue='index')
            plt.title(r'Standard $R_{zz}'+fr'(\theta={theta_show}^\circ)$')
            plt.show()
            plt.close()
            
            sns.barplot(counts_d_melt, x='variable',y='value',hue='index')
            plt.title(r'Distributed $R_{zz}'+fr'(\theta={theta_show}^\circ)$')
            plt.show()
            plt.close()
        
        c0_err = 100*np.abs(counts_df['c_0'].loc[0] \
                        - counts_d_df['c_0'].loc[0])/NUM_SHOTS
        
        c1_err = 100*np.abs(counts_df['c_1'].loc[0] \
                        - counts_d_df['c_1'].loc[0])/NUM_SHOTS
            
        new_row = pd.DataFrame({"theta": [theta], 
                                "c_0": [c0_err],
                                "c_1": [c1_err]})
            
        df_err = pd.concat([df_err, new_row], ignore_index=True)


c0_err = df_err['c_0'].to_numpy()
c1_err = df_err['c_1'].to_numpy()

theta_deg = np.rad2deg(theta_rng)
fig, ax = plt.subplots(figsize=(12,6))
ax2 = ax.twinx()
ax.set_xlabel(r'$\theta$ (deg)')
ax.set_ylabel('$Q_0$ Error Rate')
ax2.set_ylabel('$Q_1$ Error Rate')

ax.plot(theta_deg, c0_err, color='xkcd:sage', alpha=1, label='$q_0$ Error')
ax2.plot(theta_deg, c1_err, color='xkcd:pastel purple', label='$q_1$ Error')

ax.grid('on')
ax2.grid('on')
ax.legend(loc='lower left', fontsize=15)
ax2.legend(loc='upper right', fontsize=15)
plt.title(r'Distrubuted $R_{zz}$ Gate Error Over Rotation Angle')
plt.show()
plt.close()

if not BW:
    color1 = 'xkcd:sage'
    color2 = 'xkcd:pastel purple'
    
else:
    color1 = 'xkcd:black'
    color2 = 'xkcd:black'
    
fig, ax = plt.subplots(figsize=(12,6))
ax.set_xlabel(r'$\theta^\circ$')
ax.set_ylabel('Error Rate (%)')
ax.scatter(theta_deg, c0_err, color=color1, label='$q_0$ Error',
           alpha=0.7, marker='+')
ax.scatter(theta_deg, c1_err, color=color2, label='$q_1$ Error',
           marker='x',alpha=0.7)
ax.plot(theta_deg, c0_err, color=color1, ls=':', alpha=0.7)
ax.plot(theta_deg, c1_err, color=color2, ls='-.', alpha=0.7)
ax.grid('on')
ax.legend(loc='upper left', fontsize=15)
plt.title(r'Distrubuted $R_{zz}$ Gate Error Over Rotation Angle')
plt.show()
plt.close()