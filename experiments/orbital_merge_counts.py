"""Compile-only check: two-qubit gates of one dLUCJ spin-sector circuit with and without ffsim's orbital-rotation merge.

    python orbital_merge_counts.py        # writes manuscript_data/orbital_merge_counts.csv

The cut path (LUCJ.cutcircuit) decomposes the ffsim gates before transpilation, so ffsim.qiskit.PRE_INIT never merges the
first orbital rotation into the Hartree-Fock preparation; the monolithic LUCJ path keeps the ffsim gates and gets the merge.
Here the alpha spin-sector circuit of the STO-3G hydrogen chains (CCSD-initialized LUCJ, L=1, square alpha-beta pattern,
cut alpha-beta gates replaced by single-qubit operations) is transpiled both ways on a line with CZ, optimization level 3.
The unmerged count reproduces the production two_qubit_count_alpha to within a few percent.
"""
import json
import os

import ffsim
import numpy as np
import pandas as pd
from pyscf import cc, gto, scf
from qiskit import QuantumCircuit
from qiskit.circuit.library import RZGate
from qiskit.transpiler import CouplingMap
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)


def sector_circuit(n):
    mol = gto.M(atom=[('H', (0, 0, 0.74 * i)) for i in range(n)], basis='sto-3g', verbose=0)
    ccsd = cc.CCSD(scf.RHF(mol).run()).run()
    norb, nocc = n, n // 2
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(ccsd.t2, t1=ccsd.t1, n_reps=1,
                                                   interaction_pairs=([(p, p + 1) for p in range(norb - 1)], [(p, p) for p in range(norb)]))
    qc = QuantumCircuit(norb)
    qc.append(ffsim.qiskit.PrepareHartreeFockSpinlessJW(norb, nocc), range(norb))
    for mats, orb in zip(op.diag_coulomb_mats, op.orbital_rotations):
        qc.append(ffsim.qiskit.OrbitalRotationSpinlessJW(norb, orb.T.conj()), range(norb))
        qc.append(ffsim.qiskit.DiagCoulombEvolutionSpinlessJW(norb, mats[0], -1.0), range(norb))
        for p in range(norb):                   # cut alpha-beta gates: single-qubit QPD operations only
            qc.append(RZGate(0.1), [p])
        qc.append(ffsim.qiskit.OrbitalRotationSpinlessJW(norb, orb), range(norb))
    if op.final_orbital_rotation is not None:
        qc.append(ffsim.qiskit.OrbitalRotationSpinlessJW(norb, op.final_orbital_rotation), range(norb))
    qc.measure_all()
    return qc


def cz(qc, merge):
    pm = generate_preset_pass_manager(optimization_level=3, coupling_map=CouplingMap.from_line(qc.num_qubits),
                                      basis_gates=['cz', 'rz', 'sx', 'x'], seed_transpiler=1)
    if merge:
        pm.pre_init = ffsim.qiskit.PRE_INIT
        return pm.run(qc).count_ops().get('cz', 0)
    return pm.run(qc.decompose(reps=2)).count_ops().get('cz', 0)


rows = []
for n in (26, 34, 42, 50):
    qc = sector_circuit(n)
    meta = json.load(open(f'H{n}/STO-3G/L1/80000_H{n}_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_meta.json'))
    rows.append(dict(name=f'H{n}', g_production=meta['two_qubit_count_alpha'], g_unmerged=cz(qc, False), g_merged=cz(qc, True)))
    print(rows[-1], flush=True)
df = pd.DataFrame(rows)
df['saved'] = df.g_unmerged - df.g_merged
df.to_csv('manuscript_data/orbital_merge_counts.csv', index=False)
print(df.to_string(index=False))
