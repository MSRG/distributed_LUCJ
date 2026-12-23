"""Tidy result tables for the hydrogen chains and polyacenes, from valid runs only.

    python manuscript_data.py        # writes manuscript_data/chains.csv and manuscript_data/chains_v2.csv

Two shot-count campaigns, both valid, kept side by side (the 'shots' column distinguishes them):
  8x10^4 shots (prefix 80000_): LUCJ on ibm_quebec (no shot scaling), dLUCJ on ibm_pittsburgh. The original baseline.
  1x10^6 shots (prefix 1000000_): LUCJ on ibm_pittsburgh for every system, dLUCJ on ibm_pittsburgh or ibm_aachen depending
  on which counts file exists. Added 2026-10 to push batch-count (K) and subspace-size (samples_per_batch) further toward
  chemical accuracy than the 80k baseline could reach; motivation for the shot-count increase belongs in the manuscript text,
  not here.
The 10^4-shot runs (files without a shot prefix) and the 80k ibm_quebec dLUCJ runs (shot scaling applied incorrectly) are not used.

Reference energies (classical_refs.csv, see classical_refs()): three comparisons, each a variational upper bound.
  E_best ('best classical', E_ref below): the lowest of CASCI, HCI (any selection threshold) and DMRG (largest bond dimension).
  E_HCI: the lowest variational HCI energy over the threshold scan (hci_thr).  E_DMRG: the lowest variational DMRG energy (dmrg_M).
Recovered fraction of correlation energy = (E_HF - E) / (E_HF - E_ref); frac_corr_hci_pct / frac_corr_dmrg_pct use E_HCI / E_DMRG.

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


def classical_dir(name, basis):
    return f'../classical_data/nacenes/{basis}/{name}' if name in ACENES else f'../classical_data/hchains/{basis}/{name}'


def classical_refs(name, basis):
    """All classical energies of one system, and the three references the manuscript compares against.

    HCI: every variational HCI run (Dice, no PT2) at any selection threshold; energies.xlsx holds the first run at the
    default threshold 5e-4, Energy_hci_<thr>.csv the threshold scan. E_HCI is the lowest of them, hci_thr its threshold.
    DMRG: energies.xlsx holds the M=1000 runs (all systems); for undecacene and dodecacene dmrg_extrap_M4000.csv adds a
    reverse sweep from M=4000 down to M=1000, and for H34 dmrg_m2000/ one from M=2000 down to M=500. E_DMRG is the lowest variational DMRG energy (the M=4000 point where it
    exists), dmrg_M its bond dimension. The zero-discarded-weight extrapolation is an estimate, not a variational bound,
    and is kept only for the text (E_DMRG_extrap +/- E_DMRG_extrap_unc).
    E_best ('best classical'): the lowest of CASCI, E_HCI and E_DMRG. All three are variational upper bounds."""
    d = REF.get((name, basis), {})
    if 'HF' not in d:
        return None
    out = dict(name=name, basis=basis, E_HF=d['HF'], E_CASCI=d.get('CASCI', np.nan))
    hci = {5e-4: d['SCI']} if pd.notna(d.get('SCI', np.nan)) else {}
    hci_default = hci.get(5e-4, np.nan)
    for f in glob.glob(f'{classical_dir(name, basis)}/Energy_hci_*.csv'):
        thr = float(re.search(r'Energy_hci_(.+)\.csv$', f).group(1))
        t = pd.read_csv(f)
        e = t[t.Method == 'SCI'].Energy.iloc[0]
        hci[thr] = min(e, hci.get(thr, np.inf))
    if hci:
        thr = min(hci, key=hci.get)
        out.update(E_HCI=hci[thr], hci_thr=thr, E_HCI_default=min(hci_default, hci.get(5e-4, np.inf)))
    else:
        out.update(E_HCI=np.nan, hci_thr=np.nan, E_HCI_default=np.nan)
    out.update(E_DMRG=d.get('DMRG', np.nan), dmrg_M=1000 if pd.notna(d.get('DMRG', np.nan)) else np.nan,
               E_DMRG_M1000=d.get('DMRG', np.nan), E_DMRG_extrap=np.nan, E_DMRG_extrap_unc=np.nan)
    # reverse sweeps from a larger M: M=4000 for the acenes, M=2000 for H34 (classical_data/hchains/dmrg_m2000/)
    for fx in (f'{classical_dir(name, basis)}/dmrg_extrap_M4000.csv',
               f'../classical_data/hchains/dmrg_m2000/dmrg_{name}_{basis}_M2000.csv'):
        if not os.path.exists(fx):
            continue
        t = pd.read_csv(fx)
        sw = t[t.stage == 'reverse']
        top = sw.loc[sw.M.idxmax()]
        if top.energy < out['E_DMRG']:
            out.update(E_DMRG=top.energy, dmrg_M=int(top.M))
        ex = t[t.stage == 'extrapolated'].iloc[0]
        out.update(E_DMRG_extrap=ex.energy, E_DMRG_extrap_unc=ex.uncertainty)
    cands = {k: out[e] for k, e in (('CASCI', 'E_CASCI'), ('HCI', 'E_HCI'), ('DMRG', 'E_DMRG')) if pd.notna(out[e])}
    if not cands:
        return None
    k = min(cands, key=cands.get)
    if 'CASCI' in cands and cands['CASCI'] - cands[k] < 1e-6:   # exact within the active space: label ties as CASCI
        k = 'CASCI'
    out.update(E_best=cands[k], ref=k)
    return out


REFS = {}
for (n, b) in REF:
    if n in CHAINS + ACENES and b in BASES:
        r = classical_refs(n, b)
        if r is not None:
            REFS[(n, b)] = r


def reference(name, basis):
    r = REFS.get((name, basis))
    return None if r is None else (r['E_HF'], r['E_best'], r['ref'], r['E_HCI'], r['E_DMRG'])


def read_energy(f):
    lines = open(f).read().split('\n')
    return int(float(lines[4])), float(re.findall(r'-?\d+\.\d+(?:e[-+]?\d+)?', lines[5])[0])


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
                files = {}
                for f in glob.glob(pat):
                    m = re.search(rf'{tag}_(\d+)spb_(\d+)maxiter_(\d+)batches\.{ext}$', os.path.basename(f))
                    if m:
                        files[m.groups()] = (f, m, 'v2' if v2 else 'v1')
                if v2 and method == 'dLUCJ':
                    # 2026-12 reruns from the signed counts (QPD parity sign, corrected alpha|beta order, abs weights,
                    # seed 12345, saved FCIDUMP): *_dLUCJ_v3_abs_energy_*.json. They replace the v2 value of the same
                    # settings; settings without a v3 file keep the pre-fix v2 value (column 'version').
                    v3pat = f'{name}/{basis}/L1/{prefix}{name}_{basis}_L1_real_{be}_{method}_v3_abs_energy_*spb_*maxiter_*batches.json'
                    for f in glob.glob(v3pat):
                        m = re.search(r'v3_abs_energy_(\d+)spb_(\d+)maxiter_(\d+)batches\.json$', os.path.basename(f))
                        if m:
                            files[m.groups()] = (f, m, 'v3')
                for f, m, version in files.values():
                    try:
                        dim, e = reader(f)
                    except Exception:
                        continue
                    rows.append(dict(name=name, basis=basis, method=method, backend=be, shots=shots, version=version, spb=int(m.group(1)),
                                     maxiter=int(m.group(2)), batches=int(m.group(3)), subspace=dim, E=e, E_HF=hf, E_ref=eref,
                                     ref=refname, E_HCI=hci, E_DMRG=dmrg,
                                     frac_corr_pct=100 * (hf - e) / (hf - eref) if hf != eref else np.nan,
                                     frac_corr_hci_pct=100 * (hf - e) / (hf - hci) if pd.notna(hci) and hf != hci else np.nan,
                                     frac_corr_dmrg_pct=100 * (hf - e) / (hf - dmrg) if pd.notna(dmrg) and hf != dmrg else np.nan))
    # sorted so that the CSVs do not reorder when a file is added
    return pd.DataFrame(rows).sort_values(['name', 'basis', 'method', 'backend', 'shots', 'spb', 'maxiter', 'batches'], ignore_index=True)


if __name__ == '__main__':
    pd.DataFrame(REFS.values()).to_csv(f'{OUT}/classical_refs.csv', index=False)
    print('wrote', f'{OUT}/classical_refs.csv', len(REFS), 'rows')
    for fn, v2 in (('chains.csv', False), ('chains_v2.csv', True)):
        df = collect(v2)
        df.to_csv(f'{OUT}/{fn}', index=False)
        print('wrote', f'{OUT}/{fn}', len(df), 'rows')

        best = df.loc[df.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
        print(f'\n{fn}: best over SQD settings, % of correlation energy recovered')
        print(best.pivot_table(index=['name', 'basis'], columns=['method', 'shots'], values='frac_corr_pct').round(1).to_string())

