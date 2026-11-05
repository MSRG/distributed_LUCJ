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
            l = load(f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_ibm_quebec_LUCJ_meta.json') or load(f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_ibm_pittsburgh_LUCJ_meta.json')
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
    L = [r'{\scriptsize\setlength{\tabcolsep}{3pt}', r'\begin{longtable}{llrrrrrrr}', r'\caption{\textbf{Circuit metadata of the hydrogen-chain and polyacene runs} ($L=1$, $8\times10^{4}$ nominal evaluations). LUCJ (\texttt{ibm\_quebec}; \texttt{ibm\_pittsburgh} for H$_{2}$, H$_{10}$, H$_{18}$ and undecacene) where a monolithic circuit exists; '
         r'dLUCJ (\texttt{ibm\_pittsburgh}): two-qubit gates per spin-sector circuit, sampling overhead $\kappa^{2}$, number of cuts $n_{\mathrm{cut}}$, QPD subexperiments $Q$ and shots per subexperiment.} \label{tab:chain_circuits}\\',
         r'\toprule', r'Name & Basis & LUCJ $N_{\mathrm{q}}$ & LUCJ 2Q gates & dLUCJ $g_{\alpha}$ & $\kappa^{2}$ & Cuts $n_{\mathrm{cut}}$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endfirsthead',
         r'\toprule', r'Name & Basis & LUCJ $N_{\mathrm{q}}$ & LUCJ 2Q gates & dLUCJ $g_{\alpha}$ & $\kappa^{2}$ & Cuts $n_{\mathrm{cut}}$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endhead',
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
    """Batch-overwrite-fixed (v2) SQD energies. Per run set (system, basis, method, shots) the lowest batch energy over
    all K, and for that run the mean and standard deviation over its K batches (from v2_log_stats.csv)."""
    ch = pd.read_csv('manuscript_data/chains_v2.csv')
    refs = pd.read_csv('manuscript_data/chains.csv').drop_duplicates(['name', 'basis']).set_index(['name', 'basis'])
    stats = pd.read_csv('manuscript_data/v2_log_stats.csv')
    key = ['name', 'basis', 'method', 'shots', 'spb', 'maxiter', 'batches']
    ch = ch.merge(stats[key + ['E_mean', 'E_std']], on=key, how='left')
    best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
    head = (r'System & Basis & $E_{\mathrm{HF}}$ & $E_{\mathrm{CASCI}}$ & $E_{\mathrm{HCI}}$ & $E_{\mathrm{DMRG}}$ & Shots & LUCJ & dLUCJ \\',)
    L = [r'{\scriptsize\setlength{\tabcolsep}{2pt}\setlength{\LTcapwidth}{\textwidth}', r'\begin{longtable}{llrrrrlll}', r'\caption{\textbf{Energies of the hydrogen chains and polyacenes.} Classical energies in $E_{\mathrm{h}}$ (CASCI only where exact diagonalization of the active space is tractable); the asterisk marks $E_{\mathrm{ref}}$. Each LUCJ and dLUCJ entry is $E-E_{\mathrm{ref}}$ in m$E_{h}$ for the lowest batch energy over all batch counts $n_{\mathrm{b}}$ of the run set, followed in parentheses by the mean $\pm$ standard deviation over the $n_{\mathrm{b}}$ batches of that run. $E_{\mathrm{ref}}$ is the lowest of the CASCI, HCI and DMRG energies '
         r'available; -- marks systems without a monolithic LUCJ circuit. With $8\times10^{4}$ shots, LUCJ ran on \texttt{ibm\_quebec} except for H$_{2}$, H$_{10}$, H$_{18}$ and undecacene (\texttt{ibm\_pittsburgh}), and dLUCJ on \texttt{ibm\_pittsburgh}. With $10^{6}$ shots, LUCJ ran on \texttt{ibm\_pittsburgh}, and dLUCJ on \texttt{ibm\_aachen} for H$_{34}$, H$_{42}$, H$_{50}$ and icosacene and on \texttt{ibm\_pittsburgh} otherwise. Blank entries are still being post-processed.} \label{tab:chain_energies}\\',
         r'\toprule', *head, r'\midrule', r'\endfirsthead',
         r'\toprule', *head, r'\midrule', r'\endhead',
         r'\bottomrule', r'\endfoot']
    names = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    big = ('H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene')     # also run with 10^6 shots
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            if (name, basis) not in refs.index:
                continue
            r0 = refs.loc[(name, basis)]
            s = best[(best.name == name) & (best.basis == basis)]

            def cell(method, shots):
                x = s[(s.method == method) & (s.shots == shots)]
                if x.empty:
                    return '--' if method == 'LUCJ' and name in ('icosacene', 'henicosacene') else ''
                x = x.iloc[0]
                out = f'{abs(1e3 * (x.E - x.E_ref)) if abs(x.E - x.E_ref) < 5e-5 else 1e3 * (x.E - x.E_ref):.1f}'
                if pd.notna(x.E_mean):
                    out += f' ({1e3 * (x.E_mean - x.E_ref):.1f}$\\pm${1e3 * x.E_std:.1f})'
                return out
            def ref(kind, e):
                if pd.isna(e):
                    return '--'
                return f'${e:.4f}' + ('^{\\ast}$' if r0.ref == kind else '$')
            casci = r0.E_ref if r0.ref == 'CASCI' else float('nan')
            L.append(f"{latex_name(name)} & {basis} & ${r0.E_HF:.4f}$ & {ref('CASCI', casci)} & {ref('HCI', r0.E_HCI)} & {ref('DMRG', r0.E_DMRG)} & "
                     f"$8\\times10^{{4}}$ & {cell('LUCJ', 80000)} & {cell('dLUCJ', 80000)} \\\\")
            if name in big:
                L.append(f" & & & & & & $10^{{6}}$ & {cell('LUCJ', 1000000)} & {cell('dLUCJ', 1000000)} \\\\")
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


def write_random_chains(path='random_control_v2.xlsx'):
    """SI Table tab:random_chains: hardware vs uniformly random bitstrings (same number of unique strings, identical SQD
    settings and n_b) for the chains and polyacenes. Recovered fraction of the correlation energy, 100 (E_HF - E)/(E_HF - E_ref);
    per run set the hardware run with the lowest energy and its paired random run (same n_b)."""
    r = pd.read_excel(path, index_col=0)
    refs = pd.read_csv('manuscript_data/chains.csv').drop_duplicates(['name', 'basis']).set_index(['name', 'basis'])
    names = ['H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    head = r'System & Basis & Shots & Method & $n_{\mathrm{b}}$ & Hardware (\%) & Random (\%) \\'
    L = [r'\begin{tabular}{llllrrr}', r'\toprule', head, r'\midrule']
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            g = r[(r.Name == name) & (r['Basis Set'] == basis)]
            if g.empty:
                continue
            e_hf, e_ref = refs.loc[(name, basis), ['E_HF', 'E_ref']]
            frac = lambda e: (lambda f: 0.0 if abs(f) < 5e-3 else f)(100 * (e_hf - e) / (e_hf - e_ref))
            for shots in sorted(g.Shots.unique()):
                for method in ('LUCJ', 'dLUCJ'):
                    x = g[(g.Shots == shots) & (g.Distributed == method)]
                    if x.empty:
                        continue
                    x = x.sort_values('Energy_hardware').iloc[0]          # NaN hardware energies sort last
                    hw = '' if pd.isna(x.Energy_hardware) else f'{frac(x.Energy_hardware):.1f}'
                    sh = '$8\\times10^{4}$' if shots == 80000 else '$10^{6}$'
                    L.append(f"{latex_name(name)} & {basis} & {sh} & {method} & {int(x.NumBatches)} & {hw} & {frac(x.Energy_random) :.2f} \\\\")
    L += [r'\bottomrule', r'\end{tabular}']
    open(f'{OUT}/tab_random_chains.tex', 'w').write('\n'.join(L) + '\n')
    return len(L) - 6


if __name__ == '__main__':
    print('diatomic rows:', write_diatomics(), '| chain rows:', write_chains())
    write_energies()
    write_diatomic_control()
    write_random_chains()
    print('wrote', sorted(f for f in os.listdir(OUT) if f.startswith('tab_')))
