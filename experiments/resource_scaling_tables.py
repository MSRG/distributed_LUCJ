"""Numbers and LaTeX tables for the manuscript's resource-scaling sections.

    python resource_scaling_tables.py [output_dir]        # default: manuscript_tables/

Everything is computed from data in this repository:
  * circuit statistics (two-qubit gates, sampling overhead, cuts) from the *_meta.json files of the valid runs
    (dLUCJ: ibm_pittsburgh, 80,000 shots; LUCJ: ibm_quebec),
  * the raw-count diagnostics in counts_diagnostics.csv,
  * measured QPU throughput of the existing pittsburgh dLUCJ runs (median 3,121 shots/s, check_backend_limits.py),
  * gate counts of qUCCSD / UpCCGSD / UpCCD from a Jordan-Wigner compilation with OpenFermion.

Model (an order-of-magnitude argument, stated as such in the manuscript): a half circuit with g two-qubit gates runs
error-free with probability P = exp(-eps * g). A run needs a few error-free samples of the near-HF strings to move
the SQD energy off Hartree-Fock. eps is bracketed from the data itself: H34 still shows signal at 80k shots (>= 1
clean hardware shot per half) and H42 shows none (< 1).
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
CLEAN = 100                   # error-free hardware shots per half wanted
EPS_REF = 0.003               # reference per-gate error used for the ansatz comparison
N_ORB = {'H26': 26, 'H34': 34, 'H42': 42, 'H50': 50, 'undecacene': 46, 'dodecacene': 50, 'icosacene': 82, 'henicosacene': 86}


def meta(name, method):
    be = cd.BACKEND[method]
    f = f'{name}/STO-3G/L1/80000_{name}_STO-3G_L1_real_{be}_{method}_meta.json'
    return json.load(open(f)) if os.path.exists(f) else None


def sci(x, digits=2):
    """Always a x 10^k in LaTeX."""
    if x == 0:
        return '0'
    k = int(math.floor(math.log10(abs(x))))
    return f'{x / 10 ** k:.{digits - 1}f}\\times10^{{{k}}}'


def fmt(x, digits=2):
    """Plain number (2 significant digits, no exponent) for 0.01 <= |x| < 1000, otherwise scientific."""
    if x == 0:
        return '0'
    if 0.01 <= abs(x) < 1000:
        return f'{float(f"{x:.{digits}g}"):g}'
    return sci(x, digits)


def expo(x):
    """Exponent of 10^{-x} for the clean-sample probability."""
    if x < 100:
        return f'{x:.1f}'
    if x < 1e4:
        return f'{x:.0f}'
    return sci(x)


def human_time(seconds):
    if seconds < 90:
        return f'{seconds:.0f}\\,s'
    if seconds < 90 * 60:
        return f'{seconds / 60:.0f}\\,min'
    if seconds < 48 * 3600:
        h = seconds / 3600
        return f'{h:.1f}\\,h' if h < 10 else f'{h:.0f}\\,h'
    if seconds < 2 * 365 * 86400:
        return f'{seconds / 86400:.0f}\\,d'
    return f'${fmt(seconds / (365 * 86400))}$\\,yr'


def time_range(lo, hi):
    yr = 365 * 86400
    if lo >= 2 * yr:                                   # both ends in years: one unit at the end
        return f'${sci(lo / yr)}$--${sci(hi / yr)}$\\,yr'
    return f'{human_time(lo)}--{human_time(hi)}'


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

# ---------------------------------------------------------------------------------------------- eps bracket
diag = pd.read_csv('counts_diagnostics.csv')
if 'shots' not in diag:
    diag['shots'] = 80000                       # older cache files
d34 = diag[(diag.name == 'H34') & (diag.basis == 'STO-3G') & (diag.method == 'dLUCJ')].iloc[0]
d42 = diag[(diag.name == 'H42') & (diag.basis == 'STO-3G') & (diag.method == 'dLUCJ')].iloc[0]
assert d34.singles_found > 0 and d42.singles_found == 0          # signal at H34, none at H42
eps_hi = math.log(circ.loc['H34', 'hw_half_80k']) / circ.loc['H34', 'g_half']        # >= 1 clean shot at H34
eps_lo = math.log(circ.loc['H42', 'hw_half_80k']) / circ.loc['H42', 'g_half']        # < 1 clean shot at H42
eps_mid = math.sqrt(eps_lo * eps_hi)

# ---------------------------------------------------------------------------------------------- runtime table
rt = []
for name, r in circ.iterrows():
    row = dict(name=name, N=int(circ.loc[name, 'N']), g=int(circ.loc[name, 'g_half']), kappa2=float(r.kappa2), n_qubits_half=int(circ.loc[name, 'N']))
    for tag, eps in (('lo', eps_lo), ('hi', eps_hi)):
        p = math.exp(-eps * r.g_half)
        s_half = CLEAN / p
        row[f'p_{tag}'] = p
        row[f'shots_{tag}'] = 2 * s_half
        row[f'sec_{tag}'] = 2 * s_half / RATE
        row[f'req_{tag}'] = s_half / r.kappa2
    rt.append(row)
rt = pd.DataFrame(rt).set_index('name')

lines = [r'\begin{tabular}{lrrrrrr}', r'\toprule',
         r'System & $N$ & $g_{\alpha}$ & $\kappa^{2}$ & $P_{\mathrm{clean}}$ & Device shots & QPU time \\', r'\midrule']
for name, r in rt.iterrows():
    if name in ('icosacene', 'henicosacene') and False:
        continue
    sysname = {'H26': 'H$_{26}$', 'H34': 'H$_{34}$', 'H42': 'H$_{42}$', 'H50': 'H$_{50}$'}.get(name, name)
    lines.append(f"{sysname} & {int(r.N)} & {int(r.g):,} & {r.kappa2:.2f} & ${sci(r.p_hi)}$--${sci(r.p_lo)}$ & "
                 f"${sci(r.shots_lo)}$--${sci(r.shots_hi)}$ & {time_range(r.sec_lo, r.sec_hi)} \\\\")
lines += [r'\bottomrule', r'\end{tabular}']
open(f'{OUT}/tab_runtime.tex', 'w').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------------------------- diagnostics (SI)
dd = diag[(diag.basis == 'STO-3G') & (diag.shots == 80000)].copy()
dd = dd[dd.backend == dd.method.map(cd.BACKEND)]
order = ['H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene']
lines = [r'\begin{tabular}{llrrrrrr}', r'\toprule',
         r'System & Method & Valid (\%) & Random (\%) & $\langle k\rangle$ & $\langle k\rangle_{\mathrm{rand}}$ & HF singles & HF same-spin doubles \\',
         r'\midrule']
for name in order:
    for method in ('LUCJ', 'dLUCJ'):
        s = dd[(dd.name == name) & (dd.method == method)]
        if s.empty:
            continue
        s = s.iloc[0]
        sysname = {'H26': 'H$_{26}$', 'H34': 'H$_{34}$', 'H42': 'H$_{42}$', 'H50': 'H$_{50}$'}.get(name, name)
        lines.append(f"{sysname} & {method} & {s.valid_shots_pct:.2f} & {s.valid_random_pct:.2f} & {s.mean_excitation:.2f} & "
                     f"{s.mean_excitation_random:.2f} & {int(s.singles_found)}/{int(s.n_singles)} & {int(s.doubles_found)}/{int(s.n_doubles)} \\\\")
lines += [r'\bottomrule', r'\end{tabular}']
open(f'{OUT}/tab_diag.tex', 'w').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------------------------- ansatz gate counts
from openfermion import FermionOperator, jordan_wigner   # noqa: E402

rng = np.random.default_rng(7)


def cx_of(op):
    """CX count of exp(generator) as a product of Pauli rotations: 2(w-1) per string, no cancellations."""
    return sum(2 * (len(t) - 1) for t in jordan_wigner(op).terms if len(t) > 1)


def so(p, s):
    return 2 * int(p) + int(s)          # interleaved spin-orbital index


def excitation(creators, annihilators):
    """Anti-Hermitian generator T - T^dagger for one excitation, spin-orbital indices."""
    ops = tuple((i, 1) for i in creators) + tuple((i, 0) for i in reversed(annihilators))
    return gen(FermionOperator(ops))


def mean_cx(make, n_samples=150):
    return float(np.mean([cx_of(make()) for _ in range(n_samples)]))


def gen(t):
    from openfermion import hermitian_conjugated
    return t - hermitian_conjugated(t)


def ansatz_counts(N):
    occ, virt = list(range(N // 2)), list(range(N // 2, N))
    cx = {}

    def single():                                    # occupied -> virtual, spin conserving
        sg, i, a = rng.integers(2), rng.choice(occ), rng.choice(virt)
        return excitation([so(a, sg)], [so(i, sg)])

    def double_opp():                                # alpha-beta double excitation
        i, j, a, b = rng.choice(occ), rng.choice(occ), rng.choice(virt), rng.choice(virt)
        return excitation([so(a, 0), so(b, 1)], [so(i, 0), so(j, 1)])

    def double_same():                               # same-spin double excitation
        sg = rng.integers(2)
        i, j = rng.choice(occ, 2, replace=False)
        a, b = rng.choice(virt, 2, replace=False)
        return excitation([so(a, sg), so(b, sg)], [so(i, sg), so(j, sg)])

    def pair(p, q):                                  # spin-paired double: (p alpha, p beta) -> (q alpha, q beta)
        return excitation([so(q, 0), so(q, 1)], [so(p, 0), so(p, 1)])

    def gsingle():                                   # generalized single, any p != q
        sg = rng.integers(2)
        p, q = rng.choice(N, 2, replace=False)
        return excitation([so(q, sg)], [so(p, sg)])

    cx['single'], cx['double_opp'], cx['double_same'] = mean_cx(single), mean_cx(double_opp), mean_cx(double_same)
    cx['pair_ov'] = mean_cx(lambda: pair(rng.choice(occ), rng.choice(virt)))
    cx['pair_gen'] = mean_cx(lambda: pair(*rng.choice(N, 2, replace=False)))
    cx['single_gen'] = mean_cx(gsingle)
    no, nv = len(occ), len(virt)
    c = math.comb
    out = {}
    out['qUCCSD'] = dict(params=2 * no * nv + 2 * c(no, 2) * c(nv, 2) + no ** 2 * nv ** 2,
                         cx=2 * no * nv * cx['single'] + 2 * c(no, 2) * c(nv, 2) * cx['double_same'] + no ** 2 * nv ** 2 * cx['double_opp'])
    out['UpCCGSD'] = dict(params=2 * c(N, 2) + c(N, 2), cx=2 * c(N, 2) * cx['single_gen'] + c(N, 2) * cx['pair_gen'])
    out['UpCCD'] = dict(params=no * nv, cx=no * nv * cx['pair_ov'])
    return out


_cache = os.path.join('manuscript_data', 'ansatz_counts.json')
if os.path.exists(_cache):                                    # the OpenFermion sampling takes about a minute; cache it
    ans = {int(k): v for k, v in json.load(open(_cache)).items()}
else:
    ans = {N: ansatz_counts(N) for N in (10, 26, 50)}
    os.makedirs('manuscript_data', exist_ok=True)
    json.dump({str(k): v for k, v in ans.items()}, open(_cache, 'w'))
lines = [r'\begin{tabular}{llrrr}', r'\toprule', r'Ansatz & $N$ & Parameters & Two-qubit gates & $P_{\mathrm{clean}}$ at $\varepsilon=0.3\%$ \\', r'\midrule']
for name in ('qUCCSD', 'UpCCGSD', 'UpCCD'):
    for N in (10, 26, 50):
        r = ans[N][name]
        lines.append(f"{name} & {N} & ${fmt(r['params'])}$ & ${sci(r['cx'])}$ & $10^{{-{expo(EPS_REF * r['cx'] / math.log(10))}}}$ \\\\")
    lines.append(r'\addlinespace')
for N in (26, 50):
    g = circ.loc['H26' if N == 26 else 'H50']
    lines.append(f"LUCJ, dLUCJ (measured, per spin sector) & {N} & -- & ${fmt(g.g_half)}$ & $10^{{-{expo(EPS_REF * g.g_half / math.log(10))}}}$ \\\\")
lines += [r'\bottomrule', r'\end{tabular}']
open(f'{OUT}/tab_ansatz.tex', 'w').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------------------------- cutting vs teleportation
lines = [r'\begin{tabular}{lrrrr}', r'\toprule', r'System & Cuts $n$ & Cutting overhead $\kappa^{2}$ & Break-even link success $p^{\ast}=\kappa^{-2/n}$ & Ebits \\', r'\midrule']
for name in ('H34', 'H50', 'dodecacene', 'icosacene', 'henicosacene'):
    r = circ.loc[name]
    sysname = {'H34': 'H$_{34}$', 'H50': 'H$_{50}$'}.get(name, name)
    lines.append(f"{sysname} (dLUCJ, $L=1$) & {int(r.cuts)} & {r.kappa2:.2f} & {100 * r.kappa2 ** (-1 / r.cuts):.1f}\\% & {int(r.cuts)} \\\\")
lines.append(r'qUCCSD, UpCCD, UpCCGSD (any $n$) & $n$ & $9^{n}$ & $11.1\%$ & $\geq n$ \\')
lines += [r'\bottomrule', r'\end{tabular}']
open(f'{OUT}/tab_teleport.tex', 'w').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------------------------------------- macros + report
h50 = circ.loc['H50']
macros = {
    'gcoef': f'{a_fit:.2f}', 'gfitresid': f'{100 * resid:.0f}', 'epslo': f'{100 * eps_lo:.2f}', 'epshi': f'{100 * eps_hi:.2f}',
    'qpurate': f'{RATE:,.0f}', 'qpuhthirtyfour': f'{2 * circ.loc["H34", "hw_half_80k"] / RATE:.0f}',
    'gthirtyfour': f"{int(circ.loc['H34', 'g_half']):,}", 'gfortytwo': f"{int(circ.loc['H42', 'g_half']):,}",
    'gfifty': f"{int(h50.g_half):,}", 'kappafifty': f'{h50.kappa2:.2f}',
    'ucctwentysixcx': fmt(ans[26]['qUCCSD']['cx']), 'uccfiftycx': fmt(ans[50]['qUCCSD']['cx']),
    'upccgsdfiftycx': fmt(ans[50]['UpCCGSD']['cx']), 'upccdfiftycx': fmt(ans[50]['UpCCD']['cx']),
}
with open(f'{OUT}/macros.tex', 'w') as f:
    for k, v in macros.items():
        f.write(f'\\newcommand{{\\num{k}}}{{{v}}}\n')

print(f"g_half = {a_fit:.3f} N^2 (max residual {100 * resid:.0f}% over H26-H50)")
print(f"eps bracket from data: {100 * eps_lo:.3f}% (H42 no signal) to {100 * eps_hi:.3f}% (H34 signal)")
print(circ[['N', 'g_half', 'g_lucj', 'kappa2', 'cuts', 'n_sub']].round(3).to_string())
print(rt[['g', 'p_hi', 'p_lo', 'shots_lo', 'shots_hi', 'sec_lo', 'sec_hi']].to_string(float_format=lambda x: f'{x:.3g}'))
for N in (10, 26, 50):
    print(N, {k: (int(v['params']), f"{v['cx']:.3g}") for k, v in ans[N].items()})
print('wrote', sorted(os.listdir(OUT)))
