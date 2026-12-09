"""Diatomic SQD energies from the three configuration interaction solvers, against the exact target-spin FCI energy.

    python diatomic_solvers.py        # writes manuscript_data/diatomic_solvers.csv and the SI table
                                      # manuscript_data/si_diatomic_solvers.{csv,tex} (needs manuscript_data/diatomics.csv)

Every diatomic run (LUCJ on ibm_quebec, dLUCJ on ibm_aachen, 10^4 shots) was post-processed with the PySCF, Dice and Fulqrum
solvers at 10000 samples per batch, 10 iterations and 15 batches (files *_10000spb_10maxiter_15batches_{solver}.txt).
E_FCI is the exact target-spin ground state of the FCIDUMP each hardware run writes (diatomic_control.py).

The same counts were also re-post-processed after the SQD batch fix (v2, 2026-10-29) at the settings of the originally
reported energies, 20000 samples per batch, 5 iterations and 15 batches, with Fulqrum (*_v2_energy_*.json) and PySCF
(*_v2_pyscf_energy_*.json); 'reported' is the pre-fix energy those runs replace. dlucj's Fulqrum path is closed-shell only
(one pooled half-string list for both spins), so its open-shell (ms2 > 0) energies sit in the wrong particle sector.

best: per run (molecule, basis, layers, method, settings), the solver closest to E_FCI from above. Energies below E_FCI
(Dice, some open-shell runs) have left the target spin sector and are never picked; they are reported and flagged.
"""
import json
import os
import re

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
SOLVERS = ['pyscf', 'dice', 'fulqrum']
RUNS = (('LUCJ', 'ibm_quebec'), ('dLUCJ', 'ibm_aachen'))
SOLVERS_SETTINGS = '10000spb_10maxiter_15batches'
V2_SETTINGS = '20000spb_5maxiter_15batches'
V3 = os.environ.get('DIATOMIC_V3', '1') == '1'     # dLUCJ from the signed-count reruns (default since 2026-12-08)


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
                # dLUCJ: the 2026-12 reruns on the signed counts (PySCF/Fulqrum on the laptop 12-01, Dice on Nibi 12-08).
                # Fulqrum was rerun only for the closed shells (its open-shell path is wrong), so open-shell dLUCJ has none.
                tag = {'fulqrum': 'v3_abs_energy'}.get(solver, 'v3_energy') if (method == 'dLUCJ' and V3) else 'energy'
                f = f'{stem}_{backend}_{method}_{tag}_10000spb_10maxiter_15batches_{solver}.txt'
                if not os.path.exists(f):
                    continue
                rows.append(dict(molecule=r.molecule, basis=r.basis, layers=r.layers, ms2=r.ms2, method=method,
                                 settings=SOLVERS_SETTINGS, solver=solver, E=read_energy(f), E_FCI=r.E_FCI))
            for solver, tag in (('fulqrum', 'v2'), ('pyscf', 'v2_pyscf')):
                f = f'{stem}_{backend}_{method}_{tag}_energy_{V2_SETTINGS}.json'
                if not os.path.exists(f):
                    continue
                j = json.load(open(f))
                rows.append(dict(molecule=r.molecule, basis=r.basis, layers=r.layers, ms2=r.ms2, method=method,
                                 settings=V2_SETTINGS, solver=solver, E=j['final_energy'], E_FCI=r.E_FCI))
                if solver == 'fulqrum' and j.get('old_final_energy') is not None:
                    rows.append(dict(molecule=r.molecule, basis=r.basis, layers=r.layers, ms2=r.ms2, method=method,
                                     settings=V2_SETTINGS, solver='reported', E=j['old_final_energy'], E_FCI=r.E_FCI))
    df = pd.DataFrame(rows)
    df['dev_mEh'] = (df.E - df.E_FCI) * 1e3
    run = ['molecule', 'basis', 'layers', 'method', 'settings']
    # variational: only energies at or above E_FCI (1 uEh tolerance) are eligible; lower ones left the spin sector
    solved = df[(df.solver != 'reported') & (df.dev_mEh > -1e-3)]
    best = solved.loc[solved.dev_mEh.groupby([solved[c] for c in run]).idxmin()]
    df['best'] = df.index.isin(best.index)
    return df


def si_table(df):
    """One row per diatomic run: E_FCI and each solver's deviation (mEh) at matched settings; * marks the closest."""
    d = df[df.settings == SOLVERS_SETTINGS]
    t = d.pivot_table(index=['molecule', 'basis', 'layers', 'method', 'ms2', 'E_FCI'], columns='solver', values='dev_mEh')
    best = d[d.best].set_index(['molecule', 'basis', 'layers', 'method']).solver
    t = t[SOLVERS].reset_index()
    t['best'] = [best.get((r.molecule, r.basis, r.layers, r.method)) for r in t.itertuples()]
    bases = {b: i for i, b in enumerate(['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ'])}
    t = t.sort_values(['molecule', 'basis', 'layers', 'method'], key=lambda c: c.map(bases) if c.name == 'basis' else c)
    t.to_csv('manuscript_data/si_diatomic_solvers.csv', index=False)
    names = {'pyscf': 'PySCF', 'dice': 'Dice', 'fulqrum': 'Fulqrum'}
    below = d[d.dev_mEh < -1e-3]
    below_txt = (f'Below-$E_\\mathrm{{FCI}}$ energies occur in {len(below)} of {len(d)} solver results, all from '
                 + ', '.join(sorted({names[x] for x in below.solver})) + ' on open-shell runs ('
                 + ', '.join(sorted(below.molecule.unique())) + f'; down to {below.dev_mEh.min():.1f}\\,m$E_h$). ') if len(below) else ''
    lines = [r'\begin{longtable}{llcclrrrr}',
             r'\caption{Diatomic SQD energies from the PySCF, Dice and Fulqrum solvers on identical hardware counts '
             r'(10\,000 samples per batch, 10 iterations, 15 batches), as deviations from the exact target-spin FCI '
             r'energy in m$E_h$. $2S$ is the number of unpaired electrons. The lowest deviation at or above $E_\mathrm{FCI}$ in each row is in bold (ties within 1\,$\mu E_h$ all bold); '
             r'$^\dagger$ marks energies below $E_\mathrm{FCI}$, which have left the target spin sector and are never selected. ' + below_txt +
             r'Fulqrum is run closed-shell only, so its open-shell ($2S > 0$) energies are in the wrong particle sector.}\label{tab:si_diatomic_solvers}\\',
             r'\hline Molecule & Basis & $L$ & $2S$ & Ansatz & $E_\mathrm{FCI}$ ($E_h$) & PySCF & Dice & Fulqrum \\ \hline \endfirsthead',
             r'\hline Molecule & Basis & $L$ & $2S$ & Ansatz & $E_\mathrm{FCI}$ ($E_h$) & PySCF & Dice & Fulqrum \\ \hline \endhead',
             r'\hline \endfoot']
    for r in t.itertuples():
        top = min(getattr(r, s) for s in SOLVERS if pd.notna(getattr(r, s)) and getattr(r, s) > -1e-3)
        cells = []
        for s in SOLVERS:
            v = getattr(r, s)
            if pd.isna(v):
                cells.append('--')
                continue
            c = f'{v:.3f}' + (r'$^\dagger$' if v < -1e-3 else '')     # below E_FCI: outside the target spin sector
            cells.append(rf'\textbf{{{c}}}' if -1e-3 < v < top + 1e-3 else c)   # ties within 1 uEh all bold
        lines.append(f'{r.molecule} & {r.basis} & {r.layers} & {r.ms2} & {r.method} & {r.E_FCI:.6f} & ' + ' & '.join(cells) + r' \\')
    lines.append(r'\end{longtable}')
    open('manuscript_data/si_diatomic_solvers.tex', 'w').write('\n'.join(lines) + '\n')
    print('wrote manuscript_data/si_diatomic_solvers.{csv,tex}', len(t), 'rows')


if __name__ == '__main__':
    df = collect()
    df.to_csv('manuscript_data/diatomic_solvers.csv', index=False)
    print('wrote manuscript_data/diatomic_solvers.csv', len(df), 'rows')
    df['shell'] = np.where(df.ms2 > 0, 'open', 'closed')
    g = df.groupby(['settings', 'solver', 'shell']).dev_mEh
    print(pd.DataFrame({'n': g.size(), 'min': g.min(), 'median': g.median(), 'max': g.max(),
                        'within 1.6 mEh (%)': g.apply(lambda x: 100 * np.mean(np.abs(x) < 1.6))}).round(3).to_string())
    b = df[df.best]
    print('\nbest solver per run (closest to E_FCI):')
    print(b.groupby(['settings', 'shell']).solver.value_counts().unstack(fill_value=0).to_string())
    si_table(df)

