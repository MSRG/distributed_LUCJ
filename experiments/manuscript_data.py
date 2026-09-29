"""Tidy result tables for the hydrogen chains and polyacenes, from valid runs only.

    python manuscript_data.py        # writes manuscript_data/chains.csv and manuscript_data/shot_scaling_matched.csv

Valid runs: LUCJ on ibm_quebec (no shot scaling) at 10^4 shots (files without a shot prefix; 10,000 unique bitstrings) and 8x10^4
shots (prefix 80000_); dLUCJ on ibm_pittsburgh at 8x10^4 shots. The ibm_quebec dLUCJ runs (shot scaling applied incorrectly) are not used.

Reference energy: the lowest of the classical energies available (DMRG, CASCI where it exists, HCI). All of them are variational
upper bounds, so the lowest is the best reference; HCI is variational-only and not converged for these systems.
Recovered fraction of correlation energy = (E_HF - E) / (E_HF - E_ref).
"""
import glob
import os
import re

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
OUT = 'manuscript_data'
os.makedirs(OUT, exist_ok=True)
CHAINS = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50']
ACENES = ['undecacene', 'dodecacene', 'icosacene', 'henicosacene']
BASES = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ']
# No 8x10^4-shot ibm_quebec LUCJ run exists for these, so their ibm_pittsburgh LUCJ runs are used (as in compile_energies.py)
LUCJ_PITTSBURGH = {'H10', 'H18', 'undecacene'}

ref = pd.concat([pd.read_excel('../classical_data/hchains/energies.xlsx'), pd.read_excel('../classical_data/nacenes/energies.xlsx')])
REF = {}
for _, r in ref.iterrows():
    REF.setdefault((r['Name'], r['Basis Set']), {})[r['Method']] = r['Energy']


def read_energy(f):
    lines = open(f).read().split('\n')
    return int(float(lines[4])), float(re.findall(r'-?\d+\.\d+(?:e[-+]?\d+)?', lines[5])[0])


def reference(name, basis):
    d = REF.get((name, basis), {})
    cands = {k: v for k, v in d.items() if k in ('DMRG', 'CASCI', 'SCI') and pd.notna(v)}
    if 'HF' not in d or not cands:
        return None
    k = min(cands, key=cands.get)
    if 'CASCI' in cands and cands['CASCI'] - cands[k] < 1e-6:   # exact within the active space: label ties as CASCI
        k = 'CASCI'
    return d['HF'], cands[k], {'SCI': 'HCI'}.get(k, k), d.get('SCI'), d.get('DMRG')


def collect():
    rows = []
    specs = (('LUCJ', 'ibm_quebec', 10_000, ''), ('LUCJ', 'ibm_quebec', 80_000, '80000_'), ('dLUCJ', 'ibm_pittsburgh', 80_000, '80000_'),
             ('LUCJ', 'ibm_pittsburgh', 80_000, '80000_'))
    for name in CHAINS + ACENES:
        for basis in BASES:
            rf = reference(name, basis)
            if rf is None:
                continue
            hf, eref, refname, hci, dmrg = rf
            for method, be, shots, prefix in specs:
                if method == 'LUCJ' and be == 'ibm_pittsburgh' and name not in LUCJ_PITTSBURGH:
                    continue
                pat = f'{name}/{basis}/L1/{prefix}{name}_{basis}_L1_real_{be}_{method}_energy_*spb_*maxiter_*batches.txt'
                for f in glob.glob(pat):
                    b = os.path.basename(f)
                    if not prefix and re.match(r'\d+_', b):
                        continue
                    m = re.search(r'energy_(\d+)spb_(\d+)maxiter_(\d+)batches\.txt$', b)
                    if not m:
                        continue
                    try:
                        dim, e = read_energy(f)
                    except Exception:
                        continue
                    rows.append(dict(name=name, basis=basis, method=method, backend=be, shots=shots, spb=int(m.group(1)),
                                     maxiter=int(m.group(2)), batches=int(m.group(3)), subspace=dim, E=e, E_HF=hf, E_ref=eref,
                                     ref=refname, E_HCI=hci, E_DMRG=dmrg,
                                     frac_corr_pct=100 * (hf - e) / (hf - eref) if hf != eref else np.nan))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    df = collect()
    df.to_csv(f'{OUT}/chains.csv', index=False)
    print('wrote', f'{OUT}/chains.csv', len(df), 'rows')

    best = df.loc[df.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
    print('\nbest over SQD settings, % of correlation energy recovered')
    print(best.pivot_table(index=['name', 'basis'], columns=['method', 'shots'], values='frac_corr_pct').round(1).to_string())

    matched = df[(df.method == 'LUCJ') & (df.maxiter == 10) & (df.batches == 5) & (df.spb.isin([1000, 2000, 5000]))]
    both = matched.groupby(['name', 'basis', 'spb']).shots.nunique()
    keep = both[both == 2].index
    m = matched.set_index(['name', 'basis', 'spb']).loc[keep].reset_index()
    tab = m.pivot_table(index=['name', 'basis', 'spb'], columns='shots', values='frac_corr_pct').reset_index()
    tab.columns = ['name', 'basis', 'spb', 'pct_1e4', 'pct_8e4']
    tab.to_csv(f'{OUT}/shot_scaling_matched.csv', index=False)
    med = tab.groupby('name')[['pct_1e4', 'pct_8e4']].median().round(1)
    print('\nmatched SQD settings (LUCJ, ibm_quebec; medians over spb 1000/2000/5000 and bases): % correlation recovered')
    print(med.to_string())
