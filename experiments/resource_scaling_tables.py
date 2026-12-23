"""Numbers and LaTeX tables for the manuscript's resource-scaling sections.

    python resource_scaling_tables.py [output_dir]        # default: manuscript_tables/

Everything is computed from data in this repository:
  * circuit statistics (two-qubit gates, sampling overhead, cuts) from the *_meta.json files of the valid runs
    (dLUCJ: ibm_pittsburgh, 80,000 shots; LUCJ: ibm_quebec),
  * the raw-count diagnostics in counts_diagnostics.csv,
  * measured QPU throughput of the existing pittsburgh dLUCJ runs (median 3,121 shots/s, check_backend_limits.py),
  * gate and cut counts of UCCSD / UpCCGSD / SPA+GS / UpCCD from Tequila circuits (ansatz_gate_counts_tequila.py).

No noise model: the exp(-eps g) error-free-shot model, its eps bracket, the runtime table (tab_runtime.tex) and the
P_clean column of tab_ansatz.tex were removed from the manuscript on 2026-11-05, as was the cutting-vs-teleportation
break-even (tab_teleport.tex); only measured quantities remain.
"""
import glob
import json
import math
import os
import sys

import numpy as np
import pandas as pd

import counts_diagnostics as cd

OUT = sys.argv[1] if len(sys.argv) > 1 else 'manuscript_tables'
os.makedirs(OUT, exist_ok=True)
RATE = 3121.0                 # measured shots/s on ibm_pittsburgh (median of 4 dLUCJ runs)
N_ORB = {'H18': 18, 'H26': 26, 'H34': 34, 'H42': 42, 'H50': 50, 'undecacene': 46, 'dodecacene': 50, 'icosacene': 82, 'henicosacene': 86}


def meta(name, method):
    be = cd.BACKEND[method]
    f = f'{name}/STO-3G/L1/80000_{name}_STO-3G_L1_real_{be}_{method}_meta.json'
    return json.load(open(f)) if os.path.exists(f) else None


def sci(x, digits=2):
    """Always a x 10^k in LaTeX."""
    if x == 0:
        return '0'
    m, k = f'{x:.{digits - 1}e}'.split('e')
    return f'{m}\\times10^{{{int(k)}}}'


def fmt(x, digits=2):
    """Plain number (2 significant digits, no exponent) for 0.01 <= |x| < 1000, otherwise scientific."""
    if x == 0:
        return '0'
    if 0.01 <= abs(x) < 1000:
        return f'{float(f"{x:.{digits}g}"):g}'
    return sci(x, digits)


# ---------------------------------------------------------------------------------------------- circuits
rows = []
for name, n in N_ORB.items():
    d, l = meta(name, 'dLUCJ'), meta(name, 'LUCJ')
    if d is None:
        continue
    rows.append(dict(name=name, N=n, g_half=d['two_qubit_count_alpha'], kappa2=d['overhead'], cuts=len(d['cuts']),
                     n_sub=len(d['coefficients']), depth2q=d['two_qubit_depth'],
                     g_lucj=(l or {}).get('two_qubit_count'), hw_half_80k=80000 * d['overhead']))
circ = pd.DataFrame(rows).set_index('name')

chains = circ.loc[['H26', 'H34', 'H42', 'H50']]
a_fit = float((chains.g_half * chains.N ** 2).sum() / (chains.N ** 4).sum())        # g = a N^2 through the origin
resid = float(np.max(np.abs(chains.g_half / (a_fit * chains.N ** 2) - 1)))

# ---------------------------------------------------------------------------------------------- diagnostics (SI)
diag = pd.read_csv('counts_diagnostics.csv')
if 'shots' not in diag:
    diag['shots'] = 80000                       # older cache files
dd = diag[diag.shots == 80000].copy()
# main-analysis backend per method; undecacene LUCJ uses its ibm_pittsburgh run (no 8x10^4 ibm_quebec run in the analysis)
keep = (dd.backend == dd.method.map(cd.BACKEND)) & ~((dd.name == 'undecacene') & (dd.method == 'LUCJ'))
keep |= (dd.name == 'undecacene') & (dd.method == 'LUCJ') & (dd.backend == 'ibm_pittsburgh')
dd = pd.concat([dd[keep], diag[diag.shots == 1_000_000]])
order = ['H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
lines = [r'\begin{tabular}{llllrrrrrrr}', r'\toprule',
         r'System & Basis & Shots & Method & Valid (\%) & Random (\%) & $\langle \ell\rangle$ & $\langle \ell\rangle_{\mathrm{rand}}$ & $\ell_{\min}$ & Single exc. & Same-spin double exc. \\',
         r'\midrule']
for shots in (80000, 1_000_000):
    if shots != 80000:
        lines.append(r'\addlinespace')
    for name in order:
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            for method in ('LUCJ', 'dLUCJ'):
                s_ = dd[(dd.name == name) & (dd.basis == basis) & (dd.method == method) & (dd.shots == shots)]
                if s_.empty:
                    continue
                s_ = s_.iloc[0]
                sysname = {'H26': 'H$_{26}$', 'H34': 'H$_{34}$', 'H42': 'H$_{42}$', 'H50': 'H$_{50}$'}.get(name, name)
                # l_min: closest valid determinant with nonzero weight. The dLUCJ energies use abs weighting, so strings with a
                # negative recombined weight also enter configuration recovery (SI Table S8 definition since 2026-12-22).
                lmin = int(s_.min_excitation_nz) if 'min_excitation_nz' in s_ and pd.notna(s_.min_excitation_nz) else '--'
                sh = '$8\\times10^{4}$' if shots == 80000 else '$10^{6}$'
                lines.append(f"{sysname} & {basis} & {sh} & {method} & {s_.valid_shots_pct:.2f} & {s_.valid_random_pct:.2f} & "
                             f"{s_.mean_excitation:.3f}({round(1000 * s_.mean_excitation_se):.0f}) & {s_.mean_excitation_random:.2f} & {lmin} & "
                             f"{int(s_.singles_found)}/{int(s_.n_singles)} & {int(s_.doubles_found)}/{int(s_.n_doubles)} \\\\")
lines += [r'\bottomrule', r'\end{tabular}']
open(f'{OUT}/tab_diag.tex', 'w').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------------------------- ansatz gate counts
# Circuits built with Tequila and compiled to Qiskit exactly as in Jones & Jacobsen (QCE 2025,
# github.com/MSRG/Distributed_Electronic_Structure), Jordan-Wigner mapping, STO-3G hydrogen chains; two-qubit gates
# counted on the compiled circuit, cut counts = number of two-qubit gates crossing the middle of the qubit register (naive half/half cut,
# not a spin-sector cut; overheadcutting_tequila.ipynb discards its find_cuts result) (ansatz_gate_counts_tequila.py).
# UCCSD is compiled up to N = 18 only; beyond that its count is extrapolated as params(N) x (a + b N), i.e. a Pauli
# string length that grows linearly with N, fitted to N = 10 and 18. Tequila's UCCSD has no*nv + (no*nv)^2 parameters.
ANSATZE = ('UCCSD', 'UpCCGSD', 'SPA+GS', 'UpCCD')
tq = pd.read_csv(os.path.join('manuscript_data', 'ansatz_counts_tequila.csv'))
ans = {}
for _, r in tq.iterrows():
    ans.setdefault(int(r.N), {})[r.ansatz] = dict(params=int(r.params), cx=float(r.two_qubit),
                                                cuts=None if pd.isna(r.cuts) else int(r.cuts), extrapolated=False)
_u = tq[(tq.ansatz == 'UCCSD') & (tq.N.isin([10, 18]))].set_index('N')
_per = (_u.two_qubit / _u.params)
ucc_b = (_per[18] - _per[10]) / 8
ucc_a = _per[10] - 10 * ucc_b
for N in sorted(ans):
    if 'UCCSD' not in ans[N]:
        k = (N // 2) ** 2
        ans[N]['UCCSD'] = dict(params=k + k ** 2, cx=(k + k ** 2) * (ucc_a + ucc_b * N), cuts=None, extrapolated=True)
lines = [r'\begin{tabular}{llrrr}', r'\toprule', r'Ansatz & $N_{\mathrm{MO}}$ & Parameters & Two-qubit gates & Cuts \\', r'\midrule']
for name in ANSATZE:
    for N in (10, 18, 26, 50):           # N = 18: largest compiled UCCSD, anchor of its extrapolation
        r = ans[N][name]
        g = f"${sci(r['cx'])}$" + ('$^{\\ast}$' if r['extrapolated'] else '')
        cuts = f"${fmt(r['cuts'])}$" if r['cuts'] else '--'
        params = f"{r['params']:,}".replace(',', '{,}')          # exact integers, not two significant figures
        lines.append(f"{name} & {N} & ${params}$ & {g} & {cuts} \\\\")
    lines.append(r'\addlinespace')
for N in [n for n in (18, 26, 50) if f'H{n}' in circ.index]:
    g = circ.loc[f'H{N}']
    lines.append(f"dLUCJ (measured, per spin sector) & {N} & -- & ${fmt(g.g_half)}$ & {int(g.cuts)} \\\\")
lines += [r'\bottomrule', r'\end{tabular}']
open(f'{OUT}/tab_ansatz.tex', 'w').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------------------------- macros + report
h50 = circ.loc['H50']
macros = {
    'gcoef': f'{a_fit:.2f}', 'gfitresid': f'{100 * resid:.0f}',
    'qpuhthirtyfour': f'{2 * circ.loc["H34", "hw_half_80k"] / RATE:.0f}',
    'gfifty': f"{int(h50.g_half):,}",
    'uccfiftycx': fmt(ans[50]['UCCSD']['cx']), 'uccfiftyamps': fmt(ans[50]['UCCSD']['params']),
    'upccgsdfiftycx': fmt(ans[50]['UpCCGSD']['cx']), 'spagsfiftycx': fmt(ans[50]['SPA+GS']['cx']), 'upccdfiftycx': fmt(ans[50]['UpCCD']['cx']),
}
with open(f'{OUT}/macros.tex', 'w') as f:
    for k, v in macros.items():
        f.write(f'\\newcommand{{\\num{k}}}{{{v}}}\n')

print(f"g_half = {a_fit:.3f} N^2 (max residual {100 * resid:.0f}% over H26-H50)")
print(circ[['N', 'g_half', 'g_lucj', 'kappa2', 'cuts', 'n_sub']].round(3).to_string())
for N in (10, 26, 50):
    print(N, {k: (int(v['params']), f"{v['cx']:.3g}", v['cuts']) for k, v in ans[N].items()})
print('wrote', sorted(os.listdir(OUT)))
