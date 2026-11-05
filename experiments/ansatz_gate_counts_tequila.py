"""Two-qubit gate counts of the alternative ansatze, built exactly as in Jones & Jacobsen (QCE 2025).

    <python with tequila-basic 1.9.9, qiskit 1.4.2, pyscf 2.8.0> ansatz_gate_counts_tequila.py [N ...]
        # writes manuscript_data/ansatz_counts_tequila.csv (appends; default N = 2 10 18 26 34 42 50)

Circuits follow overheadcutting_tequila.ipynb of https://github.com/MSRG/Distributed_Electronic_Structure: Tequila
builds UCCSD, UpCCGSD, UpCCD and SPA+GS for the STO-3G hydrogen chains with all orbitals active and the Jordan-Wigner
mapping, compiles them to Qiskit, and we count the two-qubit gates (num_nonlocal_gates) and variational parameters.
The cut counts for the same circuits are merged from that repository's combined_tequila.xlsx (UCCSD there stops at
H18). They are the number of two-qubit gates that cross the middle of the qubit register (qubits < N_q/2 vs >= N_q/2),
i.e. a naive half/half cut that need not separate the spin sectors: the notebook calls find_cuts but overwrites its
result with these crossing gates. Its 'Sampling' column uses a stale `bases` variable and is not used here (9^cuts is).
"""
import os
import sys
import time

import numpy as np
import pandas as pd
import tequila as tq
from qiskit import QuantumCircuit

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'manuscript_data', 'ansatz_counts_tequila.csv')
DES = os.environ.get('DES_REPO', os.path.expanduser('~/Distributed_Electronic_Structure'))
ANSATZE = os.environ.get('ANSATZE', 'UpCCD,UpCCGSD,SPA+GS,UCCSD').split(',')
MAPPING = 'jordan-wigner'


def strip_measurements(circuit):
    new = QuantumCircuit(circuit.num_qubits)
    for ins in circuit.data:
        if ins.operation.name != 'measure':
            new.append(ins.operation, ins.qubits, ins.clbits)
    return new


def build(n, name):
    geom = os.path.join(DES, 'cutting_experiments', 'H2nChains', f'H{n}.xyz')
    mol = tq.quantumchemistry.Molecule(geometry=geom, basis_set='STO-3G', transformation=MAPPING,
                                       active_orbitals=list(range(n)), backend='pyscf')
    if 'SPA' in name:
        U = mol.make_ansatz(name=name, hcb=True, edges=[(i, i + 1) for i in range(0, n - 1, 2)])
    else:
        U = mol.make_ansatz(name=name)
    qc = strip_measurements(tq.compile(U, backend='qiskit').circuit)
    return qc, len(U.extract_variables())


if __name__ == '__main__':
    Ns = [int(x) for x in sys.argv[1:]] or [2, 10, 18, 26, 34, 42, 50]
    cuts = pd.read_excel(os.path.join(DES, 'cutting_experiments', 'combined_tequila.xlsx'), index_col=0)
    cuts = cuts[cuts.Mapping == MAPPING].set_index(['Method', 'H2n']).Cuts
    rows = []
    for n in Ns:
        for name in ANSATZE:
            t0 = time.time()
            qc, npar = build(n, name)
            row = dict(N=n, ansatz=name, mapping=MAPPING, params=npar, two_qubit=int(qc.num_nonlocal_gates()),
                       depth_2q=int(qc.depth(lambda x: len(x.qubits) == 2)), qubits=qc.num_qubits,
                       cuts=cuts.get((name, n), np.nan), seconds=round(time.time() - t0, 1))
            rows.append(row)
            print(row, flush=True)
            old = pd.read_csv(OUT) if os.path.exists(OUT) else pd.DataFrame()
            new = pd.concat([old[~((old.N == n) & (old.ansatz == name))] if len(old) else old, pd.DataFrame([row])])
            new.sort_values(['ansatz', 'N']).to_csv(OUT, index=False)
