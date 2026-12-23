import json
"""Numbers quoted in the manuscript text, computed from the result tables (writes manuscript_tables/numbers.tex).

    python manuscript_numbers.py
Run diatomic_control.py, manuscript_data.py and v2_log_stats.py first. Chain and polyacene energies come from the
batch-overwrite-fixed (v2) runs: lowest batch energy over all K per (system, basis, method, shots). A range with a basis
still missing is written as a red "pending" note.
"""
import os

import numpy as np
import pandas as pd

import counts_diagnostics as cd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
M = {}


def put(k, v):
    M[k] = v


d = pd.read_csv('manuscript_data/diatomics.csv')
d = d[d.E_random.notna()].copy()
put('ndiaN', f'{len(d)}')
for k, tag in (('LUCJ', 'L'), ('dLUCJ', 'D')):
    dev = np.abs(d['E_' + k] - d.E_ceiling)
    put(f'ndia{tag}exact', f'{100 * np.mean(dev < 1e-6):.0f}')
    put(f'ndia{tag}full', f'{100 * np.mean(d["sub_" + k] >= 0.999 * d.fci_dim):.0f}')
gap = (d.E_ceiling - d.E_FCI) * 1e3
op = d.ms2 > 0
put('ndiaCeilExact', f'{100 * np.mean(np.abs(gap) < 1e-3):.0f}')
put('ndiaOpenN', f'{int(op.sum())}')
put('ndiaOpenMiss', f'{int((gap[op] > 1e-3).sum())}')
put('ndiaMissLo', f'{gap[op][gap[op] > 1e-3].min():.0f}')
put('ndiaMissHi', f'{gap[op][gap[op] > 1e-3].max():.0f}')
put('ndiaMolecules', f'{d.molecule.nunique()}')

# B2/STO-3G spin-state example (open-shell discussion): the Dice solver leaves the triplet sector for a lower quintet.
# Triplet = exact target-spin energy (diatomic_exact_check.csv); quintet = Dice SQD energy (diatomic_solvers.csv,
# identical for all four LUCJ/dLUCJ, L=1/3 runs); <S^2> = full CI on the run's FCIDUMP in the (4a,2b) sector.
ex = pd.read_csv('manuscript_data/diatomic_exact_check.csv')
bb_trip = ex[(ex.molecule == 'BB') & (ex.basis == 'STO-3G')].E_exact.iloc[0]
sv = pd.read_csv('manuscript_data/diatomic_solvers.csv')
# LUCJ runs only: since the signed-count Dice reruns (2026-12-08) the dLUCJ L=1 run stops 0.26 mEh above the quintet
bb_dice = sv[(sv.molecule == 'BB') & (sv.basis == 'STO-3G') & (sv.solver == 'dice') & (sv.method == 'LUCJ') &
             (sv.settings == '10000spb_10maxiter_15batches')].E
assert len(bb_dice) == 2 and np.ptp(bb_dice) < 1e-8, bb_dice
from pyscf import fci, tools
fd = tools.fcidump.read('BB/STO-3G/L1/10000_BB_STO-3G_L1_real_ibm_aachen_dLUCJ_FCIDUMP', verbose=0)
nab = ((fd['NELEC'] + fd['MS2']) // 2, (fd['NELEC'] - fd['MS2']) // 2)
fs = fci.direct_spin1.FCI()
fs.nroots = 4  # a single-root Davidson from the default guess lands on the -48.4833 triplet, not the ground state
es, cs = fs.kernel(fd['H1'], fd['H2'], fd['NORB'], nab, ecore=fd['ECORE'])
e0, c0 = es[0], cs[0]
assert abs(e0 - bb_dice.iloc[0]) < 1e-6, (e0, bb_dice.iloc[0])  # Dice energy is the FCI ground state of this M_S sector
put('BBtripletE', f'{bb_trip:.4f}')
put('BBquintetE', f'{bb_dice.iloc[0]:.4f}')
assert abs(es[2] - es[3]) < 1e-6, es                            # the text quotes "two triplets at" this energy
put('BBtripletHighE', f'{es[2]:.4f}')
put('BBquintetSsq', f'{fci.spin_op.spin_square(c0, fd["NORB"], nab)[0]:.0f}')

ch = pd.read_csv('manuscript_data/chains_v2.csv')
ch = ch[ch.maxiter == 10]              # same run selection as tab:chain_energies
best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
PENDING = r'\dnote{pending}'


def rng(name, method, shots):
    x = best[(best.name == name) & (best.method == method) & (best.shots == shots)].frac_corr_pct.clip(lower=0)
    return (x.min(), x.max()) if len(x) == 3 else (None, None)


def pct(v, hi):
    return PENDING if v is None else f'{v:.0f}' if hi > 5 else f'{v:.1f}'


WORD = {'H26': 'Hzsix', 'H34': 'Hthreefour', 'H42': 'Hfourtwo', 'H50': 'Hfifty'}
for name in ('H26', 'H34', 'H42', 'H50'):
    for shots, sfx in ((80_000, ''), (1_000_000, 'm')):     # 'm': 10^6 shots (none for H26)
        if name == 'H26' and shots == 1_000_000:
            continue
        for meth, tag in (('LUCJ', 'b'), ('dLUCJ', 'd')):
            lo, hi = rng(name, meth, shots)
            if name != 'H50':                                # the text quotes only the upper end for H50
                put(f'{WORD[name]}{sfx}{tag}lo', pct(lo, hi or 0))
            put(f'{WORD[name]}{sfx}{tag}hi', pct(hi, hi or 0))
for name, word in (('undecacene', 'undec'), ('dodecacene', 'dodec')):
    for shots, sfx in ((80_000, ''), (1_000_000, 'm')):
        for meth, tag in (('LUCJ', 'b'), ('dLUCJ', 'd')):
            x = best[(best.name == name) & (best.method == meth) & (best.shots == shots)].frac_corr_pct.clip(lower=0)
            put(f'{word}{sfx}{tag}', PENDING if x.empty else f'{x.iloc[0]:.1f}')

# Spread over the K batches of each run (final iteration), from the job logs
st = pd.read_csv('manuscript_data/v2_log_stats.csv')
st = st[st.maxiter == 10]
# only the runs that are reported: chains_v2.csv rows (v2 LUCJ, v3 dLUCJ where the signed-counts rerun exists)
rep = pd.read_csv('manuscript_data/chains_v2.csv')
st = st.merge(rep[['name', 'basis', 'method', 'backend', 'shots', 'version', 'spb', 'maxiter', 'batches']].drop_duplicates(),
              on=['name', 'basis', 'method', 'backend', 'shots', 'version', 'spb', 'maxiter', 'batches'])
put('nbatchstdmax', f'{1e3 * st.E_std.max():.1f}')
put('nbatchgapmax', f'{1e3 * (st.E_mean - st.E_min).max():.1f}')
put('nbatchruns', f'{len(st)}')
# Determinants RAMPS selects for diagonalization (best batch), against the nominal (samples per batch)^2
for name, word in (('H18', 'Honeeight'), ('H34', 'Hthreefour'), ('H42', 'Hfourtwo'), ('H50', 'Hfifty')):
    x = st[st.name == name].dim_eff
    put(f'ndimeff{word}lo', f'{x.min():,}')
    put(f'ndimeff{word}hi', f'{x.max():,}')
put('nspb', f'{st.spb.iloc[0]:,}')

dg = pd.read_csv('counts_diagnostics.csv')
dg = dg[(dg.basis == 'STO-3G') & (dg.shots == 80_000)]
dg = dg[dg.backend == dg.method.map(cd.BACKEND)]
# only the quantities the text quotes for each system
WANT = {'H26': ('nsing', 'nsingPct'), 'H34': ('nsing',), 'H42': ('nsing', 'nvalid', 'ndbl')}
for name, want in WANT.items():
    for meth, tag in (('LUCJ', 'L'), ('dLUCJ', 'D')):
        if name == 'H34' and meth == 'LUCJ':                  # quoted as "none"
            continue
        r = dg[(dg.name == name) & (dg.method == meth)].iloc[0]
        put(f'nsing{WORD[name]}{tag}', f'{int(r.singles_found)}')
        M[f'nsingN{WORD[name]}'] = f'{int(r.n_singles)}'
        if 'nsingPct' in want:
            put(f'nsingPct{WORD[name]}{tag}', f'{100 * r.singles_found / r.n_singles:.1f}')
        if 'nvalid' in want:
            put(f'nvalid{WORD[name]}{tag}', f'{r.valid_shots_pct:.2f}')
            M[f'nvalidR{WORD[name]}'] = f'{r.valid_random_pct:.2f}'
        if 'ndbl' in want:
            put(f'ndbl{WORD[name]}{tag}', f'{int(r.doubles_found)}')
            M[f'ndblN{WORD[name]}'] = f'{int(r.n_doubles):,}'

# measured device calibration at execution time (qpu_calibration.py -> manuscript_data/qpu_calibration.csv); medians over the
# qubits / CZ couplers each circuit used. The Base/Mil ranges cover the ibm_pittsburgh/ibm_aachen runs; the ibm_quebec LUCJ runs with
# 8x10^4 evaluations (H26 on, retrieved 11-23 through the PINQ2 account) get their own Quebec range.
cal = pd.read_csv('manuscript_data/qpu_calibration.csv')
cal = cal[cal.file.str.match(r'^\d+_')]                      # campaign runs only (the unprefixed Oct-2025 quebec tests are not in the paper)
cal['shots'] = cal.file.str.split('_').str[0].astype(int)
q = cal[(cal.backend == 'ibm_quebec') & (cal.shots == 80_000) & cal.file.str.endswith('_LUCJ')]
put('etwoqQuebeclo', f'{1e3 * q.e2q_median.min():.1f}')
put('etwoqQuebechi', f'{1e3 * q.e2q_median.max():.1f}')
cal = cal[cal.backend.isin(['ibm_pittsburgh', 'ibm_aachen'])]
ml = cal[(cal.shots == 1_000_000) & cal.file.str.endswith('_LUCJ')]   # LUCJ with 1e6 evaluations (ibm_pittsburgh)
put('etwoqMilLlo', f'{1e3 * ml.e2q_median.min():.1f}')
put('etwoqMilLhi', f'{1e3 * ml.e2q_median.max():.1f}')
for shots, tag in ((80_000, 'Base'), (1_000_000, 'Mil')):
    c = cal[cal.shots == shots]
    put(f'etwoq{tag}lo', f'{1e3 * c.e2q_median.min():.1f}')
    put(f'etwoq{tag}hi', f'{1e3 * c.e2q_median.max():.1f}')
calq = pd.concat([cal, q])
put('eroLo', f'{1e3 * calq.readout_median.min():.1f}')
put('eroHi', f'{1e3 * calq.readout_median.max():.1f}')
put('eoneqHi', f'{1e4 * calq.e1q_median.max():.1f}')
for name in ('H34', 'H42', 'H50'):
    ml = json.load(open(f'{name}/STO-3G/L1/1000000_{name}_STO-3G_L1_real_ibm_pittsburgh_LUCJ_meta.json'))
    # same pair of runs as the esp* macros below: 1e6 evaluations, LUCJ on ibm_pittsburgh, dLUCJ on ibm_aachen
    md = json.load(open(f'{name}/STO-3G/L1/1000000_{name}_STO-3G_L1_real_ibm_aachen_dLUCJ_meta.json'))
    if name != 'H50':                                         # the text quotes only the H50 depths
        put(f'ncz{WORD[name]}L', f'{int(ml["two_qubit_count"]):,}')
        put(f'ncz{WORD[name]}D', f'{int(md["two_qubit_count_alpha"]):,}')
    put(f'dcz{WORD[name]}L', f'{int(ml["two_qubit_depth"])}')
    put(f'dcz{WORD[name]}D', f'{int(md["two_qubit_depth"])}')
# Gate-teleportation runtime break-even p*_tel = kappa^(-2/n_cut) (Gupta et al., Adv. Quantum Technol. 9, e70424 (2026),
# Sec. V: 9^N = 1/eta^(2N) for N cut CNOTs, generalized to CP(theta) cuts with kappa^2 from Eq. cpoverhead), and the
# estimated success probability ESP = prod (1 - eps_i) (Nishio et al. 2020) of the H34/H42 STO-3G circuits.
import circuit_tables as ctab
pt = {}
for name in ('H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene'):
    for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
        f = f'{name}/{basis}/L1/80000_{name}_{basis}_L1_real_ibm_pittsburgh_dLUCJ_meta.json'
        if os.path.exists(f):
            d = json.load(open(f))
            pt[(name, basis)] = d['overhead'] ** (-1 / len(d['cuts']))
ch_ = [v for (n, b), v in pt.items() if n.startswith('H')]
ac_ = [v for (n, b), v in pt.items() if not n.startswith('H')]
put('ptelChainLo', f'{min(ch_):.3f}'); put('ptelChainHi', f'{max(ch_):.3f}')
put('ptelAceneLo', f'{min(ac_):.3f}'); put('ptelAceneHi', f'{max(ac_):.3f}')
cal_ = pd.read_csv('manuscript_data/qpu_calibration.csv').set_index('file')
for name in ('H34', 'H42'):
    for meth, be, tag in (('LUCJ', 'ibm_pittsburgh', 'L'), ('dLUCJ', 'ibm_aachen', 'D')):
        stem = f'1000000_{name}_STO-3G_L1_real_{be}_{meth}'
        m_ = json.load(open(f'{name}/STO-3G/L1/{stem}_meta.json'))
        put(f'esp{WORD[name]}{tag}', '\\ensuremath{' + ctab.sci_tex(ctab.esp(m_, meth, cal_.loc[stem])).strip('$') + '}')
# Gap between the hardware SQD energies and the classical reference (DMRG; HCI for icosacene) from H34 on, over all
# chains >= H34 and polyacenes, both shot budgets, bases and methods (lowest batch energy per run, 10 iterations)
big = best[~best.name.isin(['H2', 'H10', 'H18', 'H26'])]
gap_ = 1e3 * (big.E - big.E_ref)
put('refgapLo', f'{gap_.min():.0f}')
put('refgapHi', f'{gap_.max():.0f}')
# Negative QPD weights of H34 STO-3G dLUCJ (Methods): share of distinct strings with negative weight over the two shot
# budgets, and share of the total absolute weight on them (set by the QPD coefficients). From qpd_negative_weight.py.
qn = pd.read_csv('manuscript_data/qpd_negative_weight.csv')
qn = qn[(qn.name == 'H34') & (qn.basis == 'STO-3G')]
put('negstrHthreefourLo', f'{qn.neg_strings_pct.min():.0f}')
put('negstrHthreefourHi', f'{qn.neg_strings_pct.max():.0f}')
# the share is set by the QPD coefficients, so both H34 STO-3G runs give the same value: quote the 8x10^4 run and check
# that the 10^6 run agrees instead of averaging them
ref = qn[qn.shots == 80_000].neg_abs_weight_pct.iloc[0]
# Since 2026-12-08 the shares come from the signed counts, where each weight also carries the measured QPD parity, so the
# two shot budgets agree only approximately (8.28 vs 8.33% at H34 STO-3G). The text quotes the 8x10^4 run.
assert np.allclose(qn.neg_abs_weight_pct, ref, atol=0.5), qn.neg_abs_weight_pct.tolist()
put('negabsHthreefour', f'{ref:.1f}')
# same share from H26 on (every shot a new string, so it equals the QPD prediction) against the polyacenes, both shot
# budgets; ranges over runs, no averaging
qa = pd.read_csv('manuscript_data/qpd_negative_weight.csv')
qa = qa[qa.group != 'diatomic']
ch_ = qa[qa.name.isin(['H26', 'H34', 'H42', 'H50'])].neg_abs_weight_pct
ac_ = qa[qa.group == 'acene'].neg_abs_weight_pct
put('negabsChainLo', f'{ch_.min():.1f}'); put('negabsChainHi', f'{ch_.max():.1f}')
put('negabsAceneLo', f'{ac_.min():.0f}'); put('negabsAceneHi', f'{ac_.max():.0f}')
with open('manuscript_tables/numbers.tex', 'w') as f:
    for k, v in M.items():
        f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
print(len(M), 'macros written')
print({k: v for k, v in list(M.items())[:12]})
