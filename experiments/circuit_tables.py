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

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.environ.get('DATA', HERE)      # checkout that holds the run files (not all of them are in git)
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
        ga, gb, dd = subexperiment_max(f)
        rows.append((mol, ORDER[basis], basis, int(L[1:]), l['n_qubits'], l['depth'], l['two_qubit_depth'], l['two_qubit_count'],
                     ga, gb, dd, d['overhead'], len(d['coefficients']), d['shots_per_subcircuit']))
    # printed order: formula, case-insensitive (B2, BBe, BC, Be2, BeC, ...)
    return sorted(rows, key=lambda r: (diatomic_name(r[0]).replace('$_', '').replace('$', '').lower(), r[1], r[3]))


def subexperiment_max(meta_path):
    """Two-qubit gate counts (alpha, beta) and two-qubit depth, each the maximum over the QPD subexperiments
    (the depth also over both spin sectors, as printed in the Overleaf SI under the D_alpha header).

    The meta JSON stores subexperiment 0 only. The subexperiment in which every cut gate is replaced by its identity
    term can compile to far fewer gates, so the SI quotes the maximum, read from the saved ISA circuits (*_alpha/beta.qpy).
    """
    from qiskit import qpy
    out, depth = [], 0
    for s in ('alpha', 'beta'):
        with open(meta_path.replace('_meta.json', f'_{s}.qpy'), 'rb') as fh:
            circs = qpy.load(fh)
        out.append(max(sum(n for g, n in c.count_ops().items() if g in ('cz', 'ecr', 'cx')) for c in circs))
        depth = max(depth, max(c.depth(lambda i: i.operation.num_qubits == 2) for c in circs))
    return out[0], out[1], depth


def diatomic_name(mol):
    """Directory name -> printed formula: homonuclear X_2, hydrides as XH (HLi -> LiH)."""
    import re
    a, b = re.fullmatch(r'([A-Z][a-z]?)([A-Z][a-z]?)', mol).groups()
    if a == b:
        return f'{a}$_2$'
    return f'{b}H' if a == 'H' else mol


def chain_rows():
    rows = []
    names = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            d = load(f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_ibm_pittsburgh_dLUCJ_meta.json')
            # the ibm_quebec LUCJ run of H26 STO-3G was saved under backend name 'default'
            # undecacene LUCJ is reported from its ibm_pittsburgh run (as in the energy and calibration tables), so its
            # circuit must come from that run too, not from the unreported ibm_quebec run (Arno round 4, S8)
            bes = ('ibm_pittsburgh',) if name == 'undecacene' else ('ibm_quebec', 'default', 'ibm_pittsburgh')
            l = next((m for be in bes
                      if (m := load(f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_{be}_LUCJ_meta.json'))), None)
            if d is None:
                continue
            rows.append((name, basis, l, d))
    return rows


def write_diatomics():
    r = diatomic_rows()
    L = [r'{\scriptsize\setlength{\tabcolsep}{2.5pt}', r'\begin{longtable}{llrrrrrrrrrr}', r'\caption{\textbf{Circuit metadata of the diatomic runs.} LUCJ (\texttt{ibm\_quebec}): qubits, depth, two-qubit depth and two-qubit gate count of the transpiled circuit. '
         r'dLUCJ (\texttt{ibm\_aachen}): two-qubit gates of the $\alpha$ and $\beta$ spin-sector circuits ($g_{\alpha}/g_{\beta}$, which differ for open shells and unequal sector sizes) and two-qubit depth of the spin-sector circuits ($D_{\alpha}$), each the maximum over the QPD subexperiments, because the subexperiment in which every cut gate is replaced by its identity term can compile to far fewer gates (for OH in STO-3G with $L=3$, 14 instead of up to 56), sampling overhead $\kappa^{2}$, number of QPD subexperiments $Q$ and shots per subexperiment for $10^{4}$ nominal evaluations.} \label{tab:diatomic_circuits}\\',
         r'\toprule', r'Name & Basis & $L$ & $N_{\mathrm{q}}$ & Depth & 2Q depth & 2Q gates & $g_{\alpha}/g_{\beta}$ & $D_{\alpha}$ & $\kappa^{2}$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endfirsthead',
         r'\toprule', r'Name & Basis & $L$ & $N_{\mathrm{q}}$ & Depth & 2Q depth & 2Q gates & $g_{\alpha}/g_{\beta}$ & $D_{\alpha}$ & $\kappa^{2}$ & $Q$ & Shots per subexp. \\', r'\midrule', r'\endhead',
         r'\bottomrule', r'\endfoot']
    for mol, _, basis, layers, nq, depth, d2, g2, ga, gb, dd, k2, Q, sh in r:
        L.append(f'{diatomic_name(mol)} & {basis} & {layers} & {nq} & {depth} & {d2} & {g2} & {ga}/{gb} & {dd} & {k2:.2f} & {Q} & {sh:,} \\\\')
    L.append(r'\end{longtable}')
    L.append('}')
    open(f'{OUT}/tab_diatomic_circuits.tex', 'w').write('\n'.join(L) + '\n')
    return len(r)


def write_chains():
    rows = chain_rows()
    head = r'Name & Basis & LUCJ $N_{\mathrm{q}}$ & LUCJ 2Q gates & dLUCJ $g_{\alpha}$ & $\kappa^{2}$ & Cuts $n_{\mathrm{cut}}$ & $Q$ & Shots per subexp. & $p^{\ast}_{\mathrm{tel}}$ \\'
    L = [r'{\scriptsize\setlength{\tabcolsep}{3pt}', r'\begin{longtable}{llrrrrrrrr}', r'\caption{\textbf{Circuit metadata of the hydrogen-chain and polyacene runs} ($L=1$, $8\times10^{4}$ nominal evaluations). LUCJ (\texttt{ibm\_quebec}; \texttt{ibm\_pittsburgh} for H$_{2}$, H$_{10}$, H$_{18}$ and undecacene) where a monolithic circuit exists; '
         r'dLUCJ (\texttt{ibm\_pittsburgh}): two-qubit gates per spin-sector circuit, sampling overhead $\kappa^{2}$, number of cuts $n_{\mathrm{cut}}$, QPD subexperiments $Q$, shots per subexperiment, '
         r'and the runtime break-even Bell-pair success probability $p^{\ast}_{\mathrm{tel}}=\kappa^{-2/n_{\mathrm{cut}}}$ of gate teleportation (Section~\ref{section:teleportation}).} \label{tab:chain_circuits}\\',
         r'\toprule', head, r'\midrule', r'\endfirsthead',
         r'\toprule', head, r'\midrule', r'\endhead',
         r'\bottomrule', r'\endfoot']
    for name, basis, l, d in rows:
        lu = ('--', '--') if l is None else (l['n_qubits'], l['two_qubit_count'])
        L.append(f"{latex_name(name)} & {basis} & {lu[0]} & {lu[1]} & {d['two_qubit_count_alpha']} & {d['overhead']:.2f} & "
                 f"{len(d['cuts'])} & {len(d['coefficients'])} & {d['shots_per_subcircuit']:,} & {d['overhead'] ** (-1 / len(d['cuts'])):.3f} \\\\")
    L.append(r'\end{longtable}')
    L.append('}')
    open(f'{OUT}/tab_chain_circuits.tex', 'w').write('\n'.join(L) + '\n')
    return len(rows)


HCI_MARK = {1e-5: '\\dagger', 1e-6: '\\ddagger'}


def UMARK(x, version=None):
    """Superscript u on a dLUCJ entry still from the pre-fix recombination without the QPD sign (v2), i.e. whose rerun
    from the signed counts (v3) has not finished yet. Empty once every dLUCJ setting has its v3 rerun."""
    v = x.version if version is None else version
    return '$^{\\mathrm{u}}$' if x.method == 'dLUCJ' and v == 'v2' else ''


def write_energies():
    """Batch-overwrite-fixed (v2) SQD energies. Per run set (system, basis, method, shots) the lowest batch energy over
    all K, and for that run the mean and standard deviation over its K batches (from v2_log_stats.csv)."""
    ch = pd.read_csv('manuscript_data/chains_v2.csv')
    ch = ch[ch.maxiter == 10]          # 20-iteration runs are not comparable; reported separately (write_energies_20iter)
    refs = pd.read_csv('manuscript_data/classical_refs.csv').set_index(['name', 'basis'])
    stats = pd.read_csv('manuscript_data/v2_log_stats.csv')
    # job-log batch statistics of the very run that is reported: same backend (80k LUCJ ran on ibm_quebec and, for H34, also
    # on ibm_pittsburgh) and same version (a v3 signed-counts rerun has its own batches); runs without a log get no parenthetical
    key = ['name', 'basis', 'method', 'backend', 'shots', 'version', 'spb', 'maxiter', 'batches']
    ch = ch.merge(stats[key + ['E_mean', 'E_std']], on=key, how='left')
    best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
    head = (r'System & Basis & $E_{\mathrm{HF}}$ & $E_{\mathrm{CASCI}}$ & $E_{\mathrm{HCI}}$ & $E_{\mathrm{DMRG}}$ & Shots & LUCJ & dLUCJ \\',)
    # caption text kept in step with SI.tex on Overleaf (one sentence per line)
    L = [r'{\tiny\setlength{\tabcolsep}{2pt}\setlength{\LTcapwidth}{\textwidth}', r'\begin{longtable}{llrrrrlll}',
         r'\caption{\textbf{Energies of the hydrogen chains and polyacenes.}' '\n'
         r'Classical energies in $E_{\mathrm{h}}$ (CASCI only where exact diagonalization of the active space is tractable); the asterisk marks the best classical energy $E_{\mathrm{ref}}$, the lowest of the CASCI, HCI and DMRG energies.' '\n'
         r'$E_{\mathrm{HCI}}$ is the lowest variational HCI energy over the selection thresholds that completed ($5\times10^{-4}$ unmarked, $^{\dagger}10^{-5}$, $^{\ddagger}10^{-6}$), and $E_{\mathrm{DMRG}}$ is the DMRG energy at bond dimension $M=1000$ ($^{\S}M=4000$, $^{\P}M=2000$).' '\n'
         r'For H$_{34}$, the energies at $M=2000$ lie 6.5, 0.67 and 0.39\,m$E_{\mathrm{h}}$ below those at $M=1000$ in STO-3G, cc-pVDZ and cc-pVTZ, and extrapolating the reverse sweep to zero discarded weight lowers them by a further 8.6, 0.02 and 0.23\,m$E_{\mathrm{h}}$ (Methods).' '\n'
         r'The deviations from $E_{\mathrm{HCI}}$ and $E_{\mathrm{DMRG}}$ are listed in Table~\ref{tab:chain_refgaps}.' '\n'
         r'Each LUCJ and dLUCJ entry is $E-E_{\mathrm{ref}}$ in m$E_{\mathrm{h}}$ for the lowest batch energy over all batch counts $n_{\mathrm{b}}$ of the run set, followed in parentheses by the mean $\pm$ standard deviation of the $n_{\mathrm{b}}$ batch energies in the final SQD iteration of that run (omitted where the job log of the run is not available).' '\n'
         r'All runs use 10 SQD iterations, and the run sets repeated with 20 iterations are listed separately in Table~\ref{tab:chain_energies_20iter}.' '\n'
         r'SQD is variational only within its own subspace, which need not contain the HF determinant, so an entry can lie at or marginally above HF (LUCJ for H$_{50}$ in cc-pVDZ with $8\times10^{4}$ evaluations, $10^{-6}$\,m$E_{\mathrm{h}}$).' '\n'
         r'-- marks systems without a monolithic LUCJ circuit.' '\n'
         r'With $8\times10^{4}$ shots, LUCJ ran on \texttt{ibm\_quebec} except for H$_{2}$, H$_{10}$, H$_{18}$ and undecacene (\texttt{ibm\_pittsburgh}), and dLUCJ on \texttt{ibm\_pittsburgh}.' '\n'
         r'With $10^{6}$ shots, LUCJ ran on \texttt{ibm\_pittsburgh}, and dLUCJ on \texttt{ibm\_aachen} for H$_{34}$, H$_{42}$, H$_{50}$ and icosacene and on \texttt{ibm\_pittsburgh} otherwise.}' '\n'
         r'\label{tab:chain_energies}\\',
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
                return out + UMARK(x)
            def ref(kind, e, mark=''):
                if pd.isna(e):
                    return '--'
                sup = mark + ('\\ast' if r0.ref == kind else '')
                return f'${e:.4f}' + (f'^{{{sup}}}$' if sup else '$')
            hmark = HCI_MARK.get(r0.hci_thr, '')
            dmark = {4000: '\\S', 2000: '\\P'}.get(r0.dmrg_M, '')
            L.append(f"{latex_name(name)} & {basis} & ${r0.E_HF:.4f}$ & {ref('CASCI', r0.E_CASCI)} & {ref('HCI', r0.E_HCI, hmark)} & {ref('DMRG', r0.E_DMRG, dmark)} & "
                     f"$8\\times10^{{4}}$ & {cell('LUCJ', 80000)} & {cell('dLUCJ', 80000)} \\\\")
            if name in big:
                L.append(f" & & & & & & $10^{{6}}$ & {cell('LUCJ', 1000000)} & {cell('dLUCJ', 1000000)} \\\\")
    L.append(r'\end{longtable}')
    L.append('}')
    open(f'{OUT}/tab_chain_energies.tex', 'w').write('\n'.join(L) + '\n')


def write_refgaps():
    """SI Table tab:chain_refgaps: the run set of tab:chain_energies (lowest batch energy over n_b, 10 iterations) against
    each of the three classical references: E - E_best, E - E_HCI and E - E_DMRG in mEh (classical_refs.csv)."""
    ch = pd.read_csv('manuscript_data/chains_v2.csv')
    ch = ch[ch.maxiter == 10]
    best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
    refs = pd.read_csv('manuscript_data/classical_refs.csv').set_index(['name', 'basis'])
    names = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    head = (r'& & & \multicolumn{3}{c}{LUCJ} & \multicolumn{3}{c}{dLUCJ} \\', r'\cmidrule(lr){4-6}\cmidrule(lr){7-9}',
            r'System & Basis & Shots & Best & HCI & DMRG & Best & HCI & DMRG \\')
    L = [r'{\small\setlength{\tabcolsep}{4pt}', r'\begin{longtable}{lllrrrrrr}',
         r'\caption{\textbf{Hydrogen chains and polyacenes against each classical reference.} $E-E_{\mathrm{X}}$ in m$E_{\mathrm{h}}$ '
         r'for the run sets of Table~\ref{tab:chain_energies} (lowest batch energy over all $n_{\mathrm{b}}$, 10 SQD iterations), with '
         r'$E_{\mathrm{X}}$ the best classical energy (the lowest of CASCI, HCI and DMRG), the lowest HCI energy over the selection '
         r'thresholds, or the DMRG energy (all listed in Table~\ref{tab:chain_energies}). Negative entries lie below that reference. '
         r'-- marks systems without a monolithic LUCJ circuit or without that reference.} \label{tab:chain_refgaps}\\',
         r'\toprule', *head, r'\midrule', r'\endfirsthead', r'\toprule', *head, r'\midrule', r'\endhead', r'\bottomrule', r'\endfoot']
    fmt = lambda v: '--' if pd.isna(v) else f'{0.0 if abs(v) < 0.05 else v:.1f}'
    n = 0
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            if (name, basis) not in refs.index:
                continue
            r0 = refs.loc[(name, basis)]
            s = best[(best.name == name) & (best.basis == basis)]
            for shots in (80000, 1000000):
                if s[s.shots == shots].empty:
                    continue
                cells = []
                for method in ('LUCJ', 'dLUCJ'):
                    x = s[(s.shots == shots) & (s.method == method)]
                    e = np.nan if x.empty else x.E.iloc[0]
                    cells += [fmt(1e3 * (e - r0[k])) for k in ('E_best', 'E_HCI', 'E_DMRG')]
                sh = '$8\\times10^{4}$' if shots == 80000 else '$10^{6}$'
                L.append(f"{latex_name(name)} & {basis} & {sh} & " + ' & '.join(cells) + ' \\\\')
                n += 1
    L += [r'\end{longtable}', '}']
    open(f'{OUT}/tab_chain_refgaps.tex', 'w').write('\n'.join(L) + '\n')
    return n


def write_energies_20iter():
    """Runs repeated with max_iterations = 20 (Methods). Same columns as tab:chain_energies, next to the 10-iteration value of
    the same run (system, basis, method, shots, n_b). Not comparable with the 10-iteration table: more iterations, and these
    were the run sets still improving after 10 iterations."""
    ch = pd.read_csv('manuscript_data/chains_v2.csv')
    stats = pd.read_csv('manuscript_data/v2_log_stats.csv')
    # job-log batch statistics of the very run that is reported: same backend (80k LUCJ ran on ibm_quebec and, for H34, also
    # on ibm_pittsburgh) and same version (a v3 signed-counts rerun has its own batches); runs without a log get no parenthetical
    key = ['name', 'basis', 'method', 'backend', 'shots', 'version', 'spb', 'maxiter', 'batches']
    ch = ch.merge(stats[key + ['E_mean', 'E_std']], on=key, how='left')
    k2 = ['name', 'basis', 'method', 'shots', 'batches']
    t = ch[ch.maxiter == 20].merge(ch[ch.maxiter == 10][k2 + ['E', 'version']], on=k2, how='left', suffixes=('', '_10'))
    L = [r'\begin{tabular}{lllllrr}', r'\toprule',
         r'System & Basis & Shots & Method & $n_{\mathrm{b}}$ & 10 iterations & 20 iterations \\', r'\midrule']
    for _, x in t.sort_values(['name', 'basis', 'method', 'batches']).iterrows():
        e10 = '' if pd.isna(x.E_10) else f'{1e3 * (x.E_10 - x.E_ref):.1f}' + UMARK(x, x.version_10)
        e20 = f'{1e3 * (x.E - x.E_ref):.1f}'
        if pd.notna(x.E_mean):
            e20 += f' ({1e3 * (x.E_mean - x.E_ref):.1f}$\\pm${1e3 * x.E_std:.1f})'
        e20 += UMARK(x)
        sh = '$8\\times10^{4}$' if x.shots == 80000 else '$10^{6}$'
        L.append(f"{latex_name(x['name'])} & {x.basis} & {sh} & {x.method} & {int(x.batches)} & {e10} & {e20} \\\\")
    L += [r'\bottomrule', r'\end{tabular}']
    open(f'{OUT}/tab_chain_energies_20iter.tex', 'w').write('\n'.join(L) + '\n')
    return len(t)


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


def write_random_chains(path='random_control_v3.xlsx'):   # v3: dLUCJ hardware from the signed reruns where done (V3_FALLBACK=1 compile_energies.py --v3 abs)
    """SI Table tab:random_chains: hardware vs random bitstrings with the correct electron numbers (as many as the run has shots, identical SQD
    settings and n_b) for the chains and polyacenes. Recovered fraction of the correlation energy, 100 (E_HF - E)/(E_HF - E_ref);
    per run set the hardware run with the lowest energy and its paired random run (same n_b)."""
    r = pd.read_excel(path, index_col=0)
    r = r[r.MaxIter == 10]             # same run selection as tab:chain_energies
    refs = pd.read_csv('manuscript_data/classical_refs.csv').set_index(['name', 'basis']).rename(columns={'E_best': 'E_ref'})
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


def esp(m, method, c):
    """Estimated success probability (Nishio et al., ACM JETC 16(3), 2020, Eq. 2): ESP = prod_i (1 - eps_i) over the gates
    and measurements of the executed circuit, here with the median CZ, sqrt(X) and readout errors of the qubits/couplers the
    circuit used (qpu_calibration.csv). X gates are given the sqrt(X) error; rz is virtual. dLUCJ: one half-circuit."""
    return esp_counts(m.get('gatecounts_alpha' if method == 'dLUCJ' else 'gatecounts') or {}, c)


def esp_counts(g, c):
    n1 = g.get('sx', 0) + g.get('x', 0)
    return ((1 - c.e2q_median) ** g.get('cz', 0) * (1 - c.e1q_median) ** n1 * (1 - c.readout_median) ** g.get('measure', 0))


def esp_sector(m, method, c, stem):
    """Per-spin-sector ESP (Arno, 2026-11-27, point 1b). SQD pairs every sampled alpha string with every sampled beta
    string, so what matters for one sector is that its own string is error-free. dLUCJ: the ESP of the alpha and of the
    beta half-circuit. LUCJ: the ESP over the gates in the backward light cone of the alpha (beta) measurements of the
    monolithic circuit, from lucj_sector_esp.py (manuscript_data/lucj_sector_esp.csv)."""
    if method == 'dLUCJ':
        ga = m.get('gatecounts_alpha') or {}
        gb = m.get('gatecounts_beta') or ga
        return esp_counts(ga, c), esp_counts(gb, c)
    if not hasattr(esp_sector, 'table'):
        f = os.path.join(HERE, 'manuscript_data', 'lucj_sector_esp.csv')
        esp_sector.table = pd.read_csv(f).set_index('file').to_dict('index') if os.path.exists(f) else {}
    sec = esp_sector.table.get(stem)
    return (sec['esp_alpha'], sec['esp_beta']) if sec is not None else (np.nan, np.nan)


def sci_tex(x):
    if not np.isfinite(x) or x <= 0:
        return '--'
    e = int(np.floor(np.log10(x)))
    return f'{x:.2f}' if e >= -1 else f'${x / 10 ** e:.1f}\\times10^{{{e}}}$'


def write_qpu_calibration(path='manuscript_data/qpu_calibration.csv'):
    """SI Table tab:qpu_calibration: per hardware run, the circuit size (from *_meta.json) next to the backend calibration in
    effect at execution time (qpu_calibration.py: backend.properties(datetime=job creation) on the physical qubits and
    two-qubit edges of the transpiled circuits). dLUCJ counts are per half-circuit (one QPD subexperiment). ibm_quebec runs:
    calibration retrieved through the PINQ2 account (IBM_QUANTUM_TOKEN_QC), job times from manuscript_data/quebec_job_times.csv."""
    cal = pd.read_csv(path).set_index('file')
    names = [f'H{n}' for n in (2, 10, 18, 26, 34, 42, 50)] + ['undecacene', 'dodecacene', 'icosacene', 'henicosacene']
    head = (r'System & Basis & Shots & Method & Backend & Date & $N_{\mathrm{2q}}$ & $D_{\mathrm{2q}}$ & '
            r'$\epsilon_{\mathrm{2q}}$ & $\epsilon_{\mathrm{1q}}$ & $\epsilon_{\mathrm{ro}}$ & $T_1$ & $T_2$ & ESP & ESP$_{\alpha}$ & ESP$_{\beta}$ \\')
    unit = r' & & & & & & & & ($10^{-3}$) & ($10^{-4}$) & ($10^{-3}$) & ($\mu$s) & ($\mu$s) & & & \\'
    L = [r'{\tiny\setlength{\tabcolsep}{3pt}\setlength{\LTcapwidth}{\textwidth}', r'\begin{longtable}{llllllrrrrrrrrrr}',
         r'\caption{\textbf{Circuit size and device calibration of every hardware run.} $N_{\mathrm{2q}}$ and $D_{\mathrm{2q}}$: '
         r'two-qubit (CZ) gate count and depth of the transpiled circuit; for dLUCJ, of one half-circuit, i.e.\ of each executed '
         r'subexperiment. Error rates and coherence times are the medians over the physical qubits (readout, $\epsilon_{\mathrm{1q}}$ '
         r'of $\sqrt{X}$, $T_1$, $T_2$) and the CZ couplers ($\epsilon_{\mathrm{2q}}$) used by the circuit, from the backend calibration '
         r'in effect when the job ran (taken 6\,min to 3\,h before execution). ESP: estimated success probability '
         r'$\prod_i(1-\epsilon_i)$ over the CZ gates, single-qubit gates ($\sqrt{X}$ and $X$, both with $\epsilon_{\mathrm{1q}}$) and measurements of the '
         r'circuit, evaluated with the median error rates of the row; for dLUCJ, of one half-circuit. '
         r'ESP$_{\alpha}$, ESP$_{\beta}$: ESP of the gates and measurements that can corrupt the $\alpha$ ($\beta$) string, '
         r'that is, for dLUCJ of the $\alpha$ ($\beta$) half-circuit and for LUCJ of the gates in the backward light cone of the '
         r'$\alpha$ ($\beta$) measurements of the transpiled circuit, evaluated with the same median error rates. '
         r'Where the gate counts of the $\beta$ half-circuit were not saved, the $\alpha$ value is used for both (closed shells, for which '
         r'the two halves are the same circuit up to layout). The calibration of the H$_{26}$ STO-3G LUCJ run on \texttt{ibm\_quebec} is not available, because '
         r'its job identifier is not returned by any of the IBM Quantum accounts used in this work, so the date of the run is unknown.} '
         r'\label{tab:qpu_calibration}\\',
         r'\toprule', head, unit, r'\midrule', r'\endfirsthead', r'\toprule', head, unit, r'\midrule', r'\endhead', r'\bottomrule', r'\endfoot']
    tex_be = lambda b: r'\texttt{' + b.replace('ibm_', '') + '}'
    n = 0
    for name in names:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            d = f'{name}/{basis}/L1'
            for shots in (80000, 1000000):
                for method in ('LUCJ', 'dLUCJ'):
                    found = []
                    # 8x10^4 LUCJ is reported on ibm_quebec from H26 on (not undecacene); list it first, followed by any
                    # ibm_pittsburgh rerun of the same circuits (the H34 same-device check)
                    if shots == 80000 and method == 'LUCJ' and name not in ('H2', 'H10', 'H18', 'undecacene'):
                        for be in ('ibm_quebec', 'default'):
                            f = f'{shots}_{name}_{basis}_L1_real_{be}_{method}'
                            if os.path.exists(f'{d}/{f}_meta.json'):
                                found.append((f, 'ibm_quebec'))
                                break
                    for be in ('ibm_pittsburgh', 'ibm_aachen'):
                        f = f'{shots}_{name}_{basis}_L1_real_{be}_{method}'
                        if f in cal.index:
                            found.append((f, be))
                    for stem, backend in found:
                        m = load(f'{d}/{stem}_meta.json') or {}
                        n2 = m.get('two_qubit_count_alpha') or m.get('two_qubit_count')
                        sh = '$8\\times10^{4}$' if shots == 80000 else '$10^{6}$'
                        row = [latex_name(name), basis, sh, method, tex_be(backend)]
                        if stem in cal.index:
                            c = cal.loc[stem]
                            row += [c.run_date[:10], str(n2), str(m.get('two_qubit_depth')), f'{1e3 * c.e2q_median:.2f}',
                                    f'{1e4 * c.e1q_median:.1f}', f'{1e3 * c.readout_median:.1f}', f'{c.t1_median_us:.0f}', f'{c.t2_median_us:.0f}',
                                    sci_tex(esp(m, method, c))] + [sci_tex(x) for x in esp_sector(m, method, c, stem)]
                        else:
                            row += ['--', str(n2), str(m.get('two_qubit_depth'))] + ['--'] * 8
                        L.append(' & '.join(row) + r' \\')
                        n += 1
    L += [r'\end{longtable}', '}']
    open(f'{OUT}/tab_qpu_calibration.tex', 'w').write('\n'.join(L) + '\n')
    return n


if __name__ == '__main__':
    print('diatomic rows:', write_diatomics(), '| chain rows:', write_chains())
    write_energies()
    print('reference-gap rows:', write_refgaps())
    print('20-iteration rows:', write_energies_20iter())
    write_diatomic_control()
    write_random_chains()
    print('qpu calibration rows:', write_qpu_calibration())
    print('wrote', sorted(f for f in os.listdir(OUT) if f.startswith('tab_')))
