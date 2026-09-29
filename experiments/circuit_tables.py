"""SI tables from valid runs only: circuit metadata and chain/acene energies.

    python circuit_tables.py [output_dir]      # default: manuscript_tables/

Valid inputs: LUCJ on ibm_quebec; dLUCJ on ibm_aachen (diatomics, 10^4 nominal shots) and ibm_pittsburgh (chains, acenes, 8x10^4 shots).
The ibm_quebec dLUCJ runs (shot scaling applied incorrectly) are not used.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
OUT = sys.argv[1] if len(sys.argv) > 1 else 'manuscript_tables'
os.makedirs(OUT, exist_ok=True)
ORDER = {'STO-3G': 0, 'cc-pVDZ': 1, 'cc-pVTZ': 2, 'cc-pVQZ': 3}


def load(path):
    return json.load(open(path)) if os.path.exists(path) else None


def latex_name(n):
    import re
    m = re.fullmatch(r'([A-Z][a-z]?)([A-Z][a-z]?)', n)
    if m and n not in ('Be',):
        pass
    return re.sub(r'H(\d+)', r'H$_{\1}$', n)


def diatomic_rows():
    rows = []
    for f in sorted(glob.glob('*/*/L*/10000_*_real_ibm_aachen_dLUCJ_meta.json')):
        mol, basis, L = f.split('/')[:3]
        d = load(f)
        l = load(f'{mol}/{basis}/{L}/{mol}_{basis}_{L}_real_ibm_quebec_LUCJ_meta.json')
        if d is None or l is None:
            continue
        rows.append((mol, ORDER[basis], basis, int(L[1:]), l['n_qubits'], l['depth'], l['two_qubit_depth'], l['two_qubit_count'],
                     d['two_qubit_count_alpha'], d['overhead'], len(d['coefficients']), d['shots_per_subcircuit']))
    return sorted(rows, key=lambda r: (r[0], r[1], r[3]))


def chain_rows():
    rows = []
    names = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            d = load(f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_ibm_pittsburgh_dLUCJ_meta.json')
            l = load(f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_ibm_quebec_LUCJ_meta.json') or load(f'{name}/{basis}/L1/{name}_{basis}_L1_real_ibm_quebec_LUCJ_meta.json')
            if d is None:
                continue
            rows.append((name, basis, l, d))
    return rows


def write_diatomics():
    r = diatomic_rows()
    L = [r'{\scriptsize\setlength{\tabcolsep}{2.5pt}', r'\begin{longtable}{llrrrrrrrrr}', r'\caption{\textbf{Circuit metadata of the diatomic runs.} LUCJ (\texttt{ibm\_quebec}): qubits, depth, two-qubit depth and two-qubit gate count of the transpiled circuit. '
         r'dLUCJ (\texttt{ibm\_aachen}): two-qubit gates per spin-sector circuit ($g_{\alpha}$), sampling overhead $\kappa^{2}$, number of QPD subexperiments $Q$ and shots per subexperiment for $10^{4}$ nominal evaluations.} \label{tab:diatomic_circuits}\\',
         r'\toprule', r'Name & Basis & $L$ & $N_{\mathrm{q}}$ & Depth & 2Q depth & 2Q gates & $g_{\alpha}$ & $\kappa^{2}$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endfirsthead',
         r'\toprule', r'Name & Basis & $L$ & $N_{\mathrm{q}}$ & Depth & 2Q depth & 2Q gates & $g_{\alpha}$ & $\kappa^{2}$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endhead',
         r'\bottomrule', r'\endfoot']
    for mol, _, basis, layers, nq, depth, d2, g2, ga, k2, Q, sh in r:
        L.append(f'{mol} & {basis} & {layers} & {nq} & {depth} & {d2} & {g2} & {ga} & {k2:.2f} & {Q} & {sh:,} \\\\')
    L.append(r'\end{longtable}')
    L.append('}')
    open(f'{OUT}/tab_diatomic_circuits.tex', 'w').write('\n'.join(L) + '\n')
    return len(r)


def write_chains():
    rows = chain_rows()
    L = [r'{\scriptsize\setlength{\tabcolsep}{3pt}', r'\begin{longtable}{llrrrrrrr}', r'\caption{\textbf{Circuit metadata of the hydrogen-chain and polyacene runs} ($L=1$, $8\times10^{4}$ nominal evaluations). LUCJ (\texttt{ibm\_quebec}, from the $8\times10^{4}$-evaluation run where it exists, otherwise from the $10^{4}$-evaluation run) where a monolithic circuit exists; '
         r'dLUCJ (\texttt{ibm\_pittsburgh}): two-qubit gates per spin-sector circuit, sampling overhead $\kappa^{2}$, number of cuts $n$, QPD subexperiments $Q$ and shots per subexperiment.} \label{tab:chain_circuits}\\',
         r'\toprule', r'Name & Basis & LUCJ $N_{\mathrm{q}}$ & LUCJ 2Q gates & dLUCJ $g_{\alpha}$ & $\kappa^{2}$ & Cuts $n$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endfirsthead',
         r'\toprule', r'Name & Basis & LUCJ $N_{\mathrm{q}}$ & LUCJ 2Q gates & dLUCJ $g_{\alpha}$ & $\kappa^{2}$ & Cuts $n$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endhead',
         r'\bottomrule', r'\endfoot']
    for name, basis, l, d in rows:
        lu = ('--', '--') if l is None else (l['n_qubits'], l['two_qubit_count'])
        L.append(f"{latex_name(name)} & {basis} & {lu[0]} & {lu[1]} & {d['two_qubit_count_alpha']} & {d['overhead']:.2f} & "
                 f"{len(d['cuts'])} & {len(d['coefficients'])} & {d['shots_per_subcircuit']:,} \\\\")
    L.append(r'\end{longtable}')
    L.append('}')
    open(f'{OUT}/tab_chain_circuits.tex', 'w').write('\n'.join(L) + '\n')
    return len(rows)


def write_energies():
    ch = pd.read_csv('manuscript_data/chains.csv')
    best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
    L = [r'{\footnotesize\setlength{\tabcolsep}{2.5pt}', r'\begin{longtable}{llrrrrr}', r'\caption{\textbf{Energies of the hydrogen chains and polyacenes} (best over the SQD settings of each run set). $E_{\mathrm{ref}}$ is the lowest of the DMRG, CASCI, and HCI energies '
         r'available; the recovered fraction is $(E_{\mathrm{HF}}-E)/(E_{\mathrm{HF}}-E_{\mathrm{ref}})$. LUCJ ran on \texttt{ibm\_quebec} except the $8\times10^{4}$ runs of H$_{10}$, H$_{18}$ and undecacene, which ran on \texttt{ibm\_pittsburgh}; dLUCJ ran on \texttt{ibm\_pittsburgh}. Blank entries have not been post-processed.} \label{tab:chain_energies}\\',
         r'\toprule', r'System & Basis & $E_{\mathrm{HF}}$ & $E_{\mathrm{ref}}$ (source) & LUCJ $10^{4}$ & LUCJ $8\times10^{4}$ & dLUCJ $8\times10^{4}$ \\', r'\midrule', r'\endfirsthead',
         r'\toprule', r'System & Basis & $E_{\mathrm{HF}}$ & $E_{\mathrm{ref}}$ (source) & LUCJ $10^{4}$ & LUCJ $8\times10^{4}$ & dLUCJ $8\times10^{4}$ \\', r'\midrule', r'\endhead',
         r'\bottomrule', r'\endfoot']
    names = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            s = best[(best.name == name) & (best.basis == basis)]
            if s.empty:
                continue
            r0 = s.iloc[0]

            def cell(method, shots):
                x = s[(s.method == method) & (s.shots == shots)]
                return '' if x.empty else f'{max(x.iloc[0].frac_corr_pct, 0):.1f}\\%'
            L.append(f"{latex_name(name)} & {basis} & {r0.E_HF:.4f} & {r0.E_ref:.4f} ({r0.ref}) & {cell('LUCJ', 10000)} & {cell('LUCJ', 80000)} & {cell('dLUCJ', 80000)} \\\\")
    L.append(r'\end{longtable}')
    L.append('}')
    open(f'{OUT}/tab_chain_energies.tex', 'w').write('\n'.join(L) + '\n')


def write_diatomic_control(path='manuscript_data/diatomics.csv'):
    """Body of SI Table tab:diatomic_control (percent of cases): solver ceiling equals exact FCI within 1 microEh; per
    sampler, within 1.6 mEh of the ceiling / within 1 microEh of it / SQD subspace equals the full FCI space."""
    d = pd.read_csv(path)
    d = d[d.E_random.notna()]
    d['mult'] = (d.ms2 + 1).map({1: 'singlet', 2: 'doublet', 3: 'triplet'})
    L = []
    for name, g in [(m, d[d.mult == m]) for m in ('singlet', 'doublet', 'triplet')] + [('all', d)]:
        cells = [f'{len(g)}', f'{100 * np.mean(np.abs(g.E_ceiling - g.E_FCI) < 1e-6):.0f}']
        for k in ('LUCJ', 'dLUCJ', 'random'):
            dev = np.abs(g['E_' + k] - g.E_ceiling)
            cells += [f'{100 * np.mean(dev < 1.6e-3):.0f}', f'{100 * np.mean(dev < 1e-6):.0f}',
                      f'{100 * np.mean(g["sub_" + k] >= 0.999 * g.fci_dim):.0f}']
        L.append(f'{name} & ' + ' & '.join(cells) + r' \\')
    open(f'{OUT}/tab_diatomic_control_rows.tex', 'w').write('\n'.join(L) + '\n')
    return L


if __name__ == '__main__':
    print('diatomic rows:', write_diatomics(), '| chain rows:', write_chains())
    write_energies()
    write_diatomic_control()
    print('wrote', sorted(f for f in os.listdir(OUT) if f.startswith('tab_')))
