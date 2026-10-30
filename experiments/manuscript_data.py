"""Tidy result tables for the hydrogen chains and polyacenes, from valid runs only.

    python manuscript_data.py        # writes manuscript_data/chains.csv and manuscript_data/chains_v2.csv

Two shot-count campaigns, both valid, kept side by side (the 'shots' column distinguishes them):
  8x10^4 shots (prefix 80000_): LUCJ on ibm_quebec (no shot scaling), dLUCJ on ibm_pittsburgh. The original baseline.
  1x10^6 shots (prefix 1000000_): LUCJ on ibm_pittsburgh for every system, dLUCJ on ibm_pittsburgh or ibm_aachen depending
  on which counts file exists. Added 2026-10 to push batch-count (K) and subspace-size (samples_per_batch) further toward
  chemical accuracy than the 80k baseline could reach; motivation for the shot-count increase belongs in the manuscript text,
  not here.
The 10^4-shot runs (files without a shot prefix) and the 80k ibm_quebec dLUCJ runs (shot scaling applied incorrectly) are not used.

Reference energy: the lowest of the classical energies available (DMRG, CASCI where it exists, HCI). All of them are variational
upper bounds, so the lowest is the best reference; HCI is variational-only and not converged for these systems.
Recovered fraction of correlation energy = (E_HF - E) / (E_HF - E_ref).

chains_v2.csv: the same table from the batch-overwrite-fixed reprocessing (repostprocess_v2.py, *_v2_energy_*.json). Every
pre-fix energy in chains.csv is affected by that bug; chains.csv stays the input of the figures until the v2 campaign is complete.
"""
import glob
import json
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
# No 8x10^4-shot ibm_quebec LUCJ counts exist for these, so their ibm_pittsburgh LUCJ runs are used instead
LUCJ_PITTSBURGH = {'H2', 'H10', 'H18', 'undecacene'}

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


def read_energy_v2(f):
    d = json.load(open(f))
    return int(d['final_subspace_dimension']), float(d['final_energy'])


def collect(v2=False):
    rows = []
    tag, ext, reader = ('v2_energy', 'json', read_energy_v2) if v2 else ('energy', 'txt', read_energy)
    specs = (('LUCJ', 'ibm_quebec', 80_000, '80000_'), ('dLUCJ', 'ibm_pittsburgh', 80_000, '80000_'), ('LUCJ', 'ibm_pittsburgh', 80_000, '80000_'),
             ('LUCJ', 'ibm_pittsburgh', 1_000_000, '1000000_'), ('dLUCJ', 'ibm_pittsburgh', 1_000_000, '1000000_'), ('dLUCJ', 'ibm_aachen', 1_000_000, '1000000_'))
    for name in CHAINS + ACENES:
        for basis in BASES:
            rf = reference(name, basis)
            if rf is None:
                continue
            hf, eref, refname, hci, dmrg = rf
            for method, be, shots, prefix in specs:
                # The ibm_quebec/ibm_pittsburgh LUCJ split only applies to the 80k baseline; every
                # 1M-shot LUCJ rerun is on ibm_pittsburgh regardless of system (see postprocess_fulqrum_cluster.py).
                if method == 'LUCJ' and shots == 80_000 and (be == 'ibm_pittsburgh') != (name in LUCJ_PITTSBURGH):
                    continue
                if v2:
                    pat = f'{name}/{basis}/L1/{prefix}{name}_{basis}_L1_real_{be}_{method}_v2_energy_*spb_*maxiter_*batches.json'
                else:
                    pat = f'{name}/{basis}/L1/{prefix}{name}_{basis}_L1_real_{be}_{method}_energy_*spb_*maxiter_*batches.txt'
                for f in glob.glob(pat):
                    b = os.path.basename(f)
                    m = re.search(rf'{tag}_(\d+)spb_(\d+)maxiter_(\d+)batches\.{ext}$', b)
                    if not m:
                        continue
                    try:
                        dim, e = reader(f)
                    except Exception:
                        continue
                    rows.append(dict(name=name, basis=basis, method=method, backend=be, shots=shots, spb=int(m.group(1)),
                                     maxiter=int(m.group(2)), batches=int(m.group(3)), subspace=dim, E=e, E_HF=hf, E_ref=eref,
                                     ref=refname, E_HCI=hci, E_DMRG=dmrg,
                                     frac_corr_pct=100 * (hf - e) / (hf - eref) if hf != eref else np.nan))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    for fn, v2 in (('chains.csv', False), ('chains_v2.csv', True)):
        df = collect(v2)
        df.to_csv(f'{OUT}/{fn}', index=False)
        print('wrote', f'{OUT}/{fn}', len(df), 'rows')

        best = df.loc[df.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
        print(f'\n{fn}: best over SQD settings, % of correlation energy recovered')
        print(best.pivot_table(index=['name', 'basis'], columns=['method', 'shots'], values='frac_corr_pct').round(1).to_string())

