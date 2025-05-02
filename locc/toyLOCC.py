#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 30 13:24:43 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, \
    transpile
from qiskit_ibm_runtime import QiskitRuntimeService, Session, \
    SamplerV2 as Sampler, EstimatorV2 as Estimator
from qiskit.visualization import plot_histogram
from qiskit_ibm_runtime.fake_provider import FakeQuebec
# from qiskit_aer import AerSimulator

from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager


# Style paramters
STYLE= 'iqp-dark' # 'bw'

QUBITS = (QuantumRegister(1, name=r'q_{0}'), QuantumRegister(1, name=r'q_{a}'),
    QuantumRegister(1, name=r'q_{b}'), QuantumRegister(1, name=r'q_{1}'))

CLBITS = ClassicalRegister(2, name='c')
CIRCUIT = QuantumCircuit(*QUBITS, CLBITS)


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
    
    # CLBITS = (ClassicalRegister(1, name=r'c_a'),
    #           ClassicalRegister(1, name=r'c_0'),
    #           ClassicalRegister(1, name=r'c_b'),
    #           ClassicalRegister(1, name=r'c_1'),)
    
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
    
    theta_rng = np.linspace(0, np.pi, 180)
    
    circuit, c0, c1 = Rzz(theta, show=True)
    circuit_d, c0d, c1d = dRzz(theta, show=True)
    
    # circuit, c0_rng, c1_rng = Rzz(theta_rng)
    # circuit, c0d_rng, c1d_rng = dRzz(theta_rng)
    
    backend = FakeQuebec()

    
    pm = generate_preset_pass_manager(optimization_level=1, backend=backend)
    t_circuit = pm.run(circuit)
    t_circuit_d = pm.run(circuit_d)
    
    service = QiskitRuntimeService()
    sampler = Sampler(mode=backend)
    
    job = sampler.run([t_circuit], shots=1000)
    job_d = sampler.run([t_circuit_d], shots=1000)
    
    pub_result = job.result()[0]
    pub_result_d = job_d.result()[0]
    
    counts = pub_result.data
    counts_d = pub_result_d.data
    
    plot_histogram(pub_result)
    plt.show()
    plt.close()
    
    plot_histogram(pub_result_d)
    plt.show()
    plt.close()

    # backend = service.least_busy(operational=True, simulator=False)
    # session = Session(backend=backend)
    # estimator = Estimator(mode=session)
    # sampler = Sampler(mode=session)
    
    # transpiled_circuit = transpile(circuit, backend)
    
    # isa_circuit = pass_manager.run(CIRCUIT)
    # job = sampler.run([isa_circuit],shots=100)