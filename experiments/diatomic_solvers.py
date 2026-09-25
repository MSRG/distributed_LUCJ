"""Diatomic SQD energies from the three configuration interaction solvers, against the exact target-spin FCI energy.

    python diatomic_solvers.py        # writes manuscript_data/diatomic_solvers.csv (needs manuscript_data/diatomics.csv)

Every diatomic run (LUCJ on ibm_quebec, dLUCJ on ibm_aachen, 10^4 shots) was post-processed with the PySCF, Dice and Fulqrum
solvers at 10000 samples per batch, 10 iterations and 15 batches (files *_10000spb_10maxiter_15batches_{solver}.txt).
E_FCI is the exact spin-adapted ground state of the FCIDUMP the circuits were built from (diatomic_control.py).
"""
import os
import re

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
SOLVERS = ['pyscf', 'dice', 'fulqrum']
RUNS = (('LUCJ', 'ibm_quebec'), ('dLUCJ', 'ibm_aachen'))


def read_energy(path):
    lines = open(path).read().split('\n')
    return float(re.findall(r'-?\d+\.\d+(?:e[-+]?\d+)?', lines[5])[0])


def collect():
    d = pd.read_csv('manuscript_data/diatomics.csv')
    rows = []
    for _, r in d.iterrows():
        stem = f'{r.molecule}/{r.basis}/L{r.layers}/10000_{r.molecule}_{r.basis}_L{r.layers}_real'
        for method, backend in RUNS:
            for solver in SOLVERS:
                f = f'{stem}_{backend}_{method}_energy_10000spb_10maxiter_15batches_{solver}.txt'
                if not os.path.exists(f):
                    continue
                e = read_energy(f)
                rows.append(dict(molecule=r.molecule, basis=r.basis, layers=r.layers, ms2=r.ms2, method=method,
                                 solver=solver, E=e, E_FCI=r.E_FCI, dev_mEh=(e - r.E_FCI) * 1e3))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    df = collect()
    df.to_csv('manuscript_data/diatomic_solvers.csv', index=False)
    print('wrote manuscript_data/diatomic_solvers.csv', len(df), 'rows')
    df['shell'] = np.where(df.ms2 > 0, 'open', 'closed')
    g = df.groupby(['solver', 'shell']).dev_mEh
    print(pd.DataFrame({'n': g.size(), 'min': g.min(), 'median': g.median(), 'max': g.max(),
                        'within 1.6 mEh (%)': g.apply(lambda x: 100 * np.mean(np.abs(x) < 1.6))}).round(3).to_string())
