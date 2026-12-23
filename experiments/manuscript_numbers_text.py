"""Numbers in the abstract and Results that used to be typed into MANUSCRIPT.tex / SI.tex by hand
(writes manuscript_tables/numbers_text.tex, pasted into both Overleaf preambles next to numbers.tex).

    python manuscript_numbers_text.py

Run after manuscript_data.py, circuit_tables.py and counts_diagnostics.py. Same run selection as manuscript_numbers.py
(10 SQD iterations, lowest batch energy per system, basis, method, shots and device). Rounding is ordinary rounding to
the precision the text quotes, so a bound such as "at least 99.8%" is only as tight as that rounding. verify_numbers.py
checks every macro written here against Overleaf.
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
M = {}


def put(k, v):
    assert re.fullmatch(r'[A-Za-z]+', k), k
    assert k not in M, k
    M[k] = v


def f1(x):
    return f'{x:.1f}'


def f0(x):
    return f'{x:,.0f}'


def sci(x, nd=1):
    """1.3e4 -> 1.3\\times10^{4} (for use inside math mode)."""
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    if round(m, nd) >= 10:
        m, e = m / 10, e + 1
    return f'{m:.{nd}f}\\times10^{{{e}}}'


# ---------------------------------------------------------------- diatomics (Results: benchmark calculations)
d = pd.read_csv('manuscript_data/diatomics.csv')
d = d[d.E_random.notna()].copy()
diff = 1e3 * (d.E_LUCJ - d.E_dLUCJ).abs()
put('ndiaMaxDiff', f'{diff.max():.2f}')                                  # mEh, largest |LUCJ - dLUCJ| over all pairs
for b, w in (('STO-3G', 'Sto'), ('cc-pVDZ', 'Dz'), ('cc-pVTZ', 'Tz'), ('cc-pVQZ', 'Qz')):
    put(f'maeDia{w}', sci(diff[d.basis == b].mean()))
    for L in (1, 3):
        v = diff[(d.basis == b) & (d.layers == L)].mean()
        if v >= 1e-10:                                   # below 10^-10 (cc-pVDZ/TZ at L=3) is checked in fact_checks.py
            put(f'maeDia{w}L{"one" if L == 1 else "three"}', sci(v))
# random-string misses ("all but one") are checked in fact_checks.py

# ---------------------------------------------------------------- chains: best batch per run (10 iterations)
ch = pd.read_csv('manuscript_data/chains_v2.csv')
c10 = ch[ch.maxiter == 10].copy()
best = c10.loc[c10.groupby(['name', 'basis', 'method', 'shots', 'backend']).E.idxmin()].copy()
best['dref'] = 1e3 * (best.E - best.E_ref)
best['ddmrg'] = 1e3 * (best.E - best.E_DMRG)
small = best[best.name.isin(['H2', 'H10', 'H18']) & (best.shots == 80_000)]
dia_ok = ((d.E_LUCJ - d.E_ceiling).abs() < 1.6e-3) & ((d.E_dLUCJ - d.E_ceiling).abs() < 1.6e-3)
assert dia_ok.all() and (small.dref < 1.6).all()
put('nCalcChemAcc', f'{2 * len(d) + len(small)}')                        # LUCJ + dLUCJ diatomics, plus H2-H18 runs
put('nChainsSmallQubitsMax', f'{2 * int(small.name.str[1:].astype(int).max())}')
# ordinary rounding; the text quotes these as ranges ("99.8--100%", "0.0--0.3 mEh")
put('fracSmallMin', f1(small.frac_corr_pct.min()))
put('fracSmallMinL', f1(small[small.method == 'LUCJ'].frac_corr_pct.min()))
put('fracSmallMinD', f1(small[small.method == 'dLUCJ'].frac_corr_pct.min()))
sl = small[small.method == 'LUCJ']
put('dRefSmallLucjMax', f1(sl.dref.max()))
put('dDmrgSmallLucjMax', f1(sl.ddmrg.max()))
pv = small.pivot_table(index=['name', 'basis'], columns='method', values='E')
put('dSmallSameDevMax', f'{1e3 * (pv.LUCJ - pv.dLUCJ).abs().max():.2f}')

refs = pd.read_csv('manuscript_data/classical_refs.csv').set_index(['name', 'basis'])
hci_dmrg = 1e3 * (refs.E_HCI - refs.E_DMRG)
put('hciBelowDmrgHzsixMax', f1(-hci_dmrg.loc[[('H26', 'STO-3G'), ('H26', 'cc-pVTZ')]].min()))
for name, w in (('undecacene', 'Undec'), ('dodecacene', 'Dodec'), ('henicosacene', 'Henic')):
    v = hci_dmrg.loc[(name, 'STO-3G')]
    put(f'hciAboveDmrg{w}', f1(v) if v < 20 else f0(v))
put('hciBelowDmrgIcos', f0(-hci_dmrg.loc[('icosacene', 'STO-3G')]))

h26 = best[(best.name == 'H26') & (best.shots == 80_000)].set_index(['basis', 'method'])
for b, w in (('STO-3G', 'Sto'), ('cc-pVDZ', 'Dz'), ('cc-pVTZ', 'Tz')):
    for m, t in (('LUCJ', 'L'), ('dLUCJ', 'D')):
        put(f'dRefHzsix{w}{t}', f1(h26.loc[(b, m), 'dref']))
        if b == 'cc-pVTZ':
            put(f'dDmrgHzsix{w}{t}', f1(h26.loc[(b, m), 'ddmrg']))

# H34 with 8x10^4 evaluations, every n_b (tab:h34_samedevice columns from chains_v2.csv)
h34 = c10[(c10.name == 'H34') & (c10.shots == 80_000)]
for m, be, t in (('LUCJ', 'ibm_quebec', 'L'), ('dLUCJ', 'ibm_pittsburgh', 'D')):
    x = h34[(h34.method == m) & (h34.backend == be)].frac_corr_pct
    put(f'HthreefourAllNb{t}lo', f0(x.min()))
    put(f'HthreefourAllNb{t}hi', f0(x.max()))
q = h34[(h34.method == 'LUCJ') & (h34.backend == 'ibm_quebec') & (h34.basis == 'cc-pVTZ')].set_index('batches').frac_corr_pct
for nb, w in ((10, 'ten'), (15, 'fifteen'), (20, 'twenty')):
    put(f'HthreefourQuebecTz{w}', f1(q.loc[nb]))
# best over n_b per basis (SI caption of tab:h34_samedevice)
bb = best[(best.name == 'H34') & (best.shots == 80_000)].set_index(['method', 'basis']).frac_corr_pct
for m, t in (('LUCJ', 'L'), ('dLUCJ', 'D')):
    for b, w in (('STO-3G', 'Sto'), ('cc-pVDZ', 'Dz'), ('cc-pVTZ', 'Tz')):
        put(f'HthreefourBest{t}{w}', f1(bb.loc[(m, b)]))

# LUCJ rerun on ibm_pittsburgh (the dLUCJ device) with 8x10^4 evaluations: per-n_b energy files, not in chains_v2.csv
rows = []
for f in sorted(glob.glob('H34/*/L1/80000_H34_*_L1_real_ibm_pittsburgh_LUCJ_v2_energy_20000spb_10maxiter_*batches.json')):
    j = json.load(open(f))
    b, nb = f.split('/')[1], int(re.search(r'_(\d+)batches', f).group(1))
    e_hf, e_ref = refs.loc[('H34', b), ['E_HF', 'E_best']]
    rows.append(dict(basis=b, batches=nb, P=100 * (e_hf - j['min_energy']) / (e_hf - e_ref)))
sd = pd.DataFrame(rows).set_index(['basis', 'batches'])
for (m, be), col in ((('LUCJ', 'ibm_quebec'), 'Q'), (('dLUCJ', 'ibm_pittsburgh'), 'D')):
    sd[col] = h34[(h34.method == m) & (h34.backend == be)].set_index(['basis', 'batches']).frac_corr_pct
assert sd.notna().all().all() and len(sd) == 9, sd
bestP = sd.P.groupby(level=0).max()
put('HthreefourPblo', f0(bestP.min())); put('HthreefourPbhi', f0(bestP.max()))
put('HthreefourPalllo', f0(sd.P.min())); put('HthreefourPallhi', f0(sd.P.max()))
put('HthreefourPStolo', f0(sd.loc['STO-3G'].P.min())); put('HthreefourPStohi', f0(sd.loc['STO-3G'].P.max()))
put('HthreefourPSto', f0(bestP.loc['STO-3G']))
for b, w in (('STO-3G', 'Sto'), ('cc-pVDZ', 'Dz'), ('cc-pVTZ', 'Tz')):
    put(f'HthreefourBestP{w}', f1(bestP.loc[b]))
dq = (sd.P - sd.Q)
put('HthreefourPQDzMax', f0(np.ceil(dq.loc['cc-pVDZ'].abs().max())))                     # "within N points": rounded up
st_tz = dq.loc[['STO-3G', 'cc-pVTZ']]
put('HthreefourPQlo', f0(st_tz.min())); put('HthreefourPQhi', f0(st_tz.max()))
dd = sd.D - sd.P
put('HthreefourDPlo', f0(dd.min())); put('HthreefourDPhi', f0(dd.max()))
T = [r'\begin{tabular}{lrrrr}', r'\toprule',
     r'Basis & $n_{\mathrm{b}}$ & LUCJ, \texttt{ibm\_quebec} & LUCJ, \texttt{ibm\_pittsburgh} & dLUCJ, \texttt{ibm\_pittsburgh} \\', r'\midrule']
for b in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
    for i, nb in enumerate((10, 15, 20)):
        x = sd.loc[(b, nb)]
        T.append(f"{b if i == 0 else ''} & {nb} & {x.Q:.1f} & {x.P:.1f} & {x.D:.1f} \\\\")
T += [r'\bottomrule', r'\end{tabular}']
open('manuscript_tables/tab_h34_samedevice.tex', 'w').write('\n'.join(T) + '\n')

# Repeated (unseeded) post-processing of the same H34 run sets on another cluster (duplicate_runs/index.csv)
dup = pd.read_csv('duplicate_runs/index.csv')
dup = dup[dup.file.str.contains('/80000_H34_') & ~dup.file.str.contains('UNIFORM')].copy()
dup['basis'] = dup.file.str.split('/').str[1]
dup['nb'] = dup.file.str.extract(r'_(\d+)batches').astype(int)
dup['dE'] = 1e3 * (dup.min_energy_repo_previous - dup.min_energy_cluster).abs()
dup['dpp'] = [d_ / (1e3 * (refs.loc[('H34', b), 'E_HF'] - refs.loc[('H34', b), 'E_best'])) * 100 for d_, b in zip(dup.dE, dup.basis)]
ten, fif = dup[dup.nb == 10], dup[dup.nb == 15].sort_values('dE')
assert len(ten) == 6 and len(fif) == 2, dup
put('repTenLo', f1(ten.dE.min())); put('repTenHi', f1(ten.dE.max()))
put('repTenPpLo', f1(ten.dpp.min())); put('repTenPpHi', f1(ten.dpp.max()))
put('repFifA', f0(fif.dE.iloc[0])); put('repFifB', f0(fif.dE.iloc[1]))
put('repFifPpA', f0(fif.dpp.iloc[0])); put('repFifPpB', f0(fif.dpp.iloc[1]))
put('repMaxPp', f0(dup.dpp.max()))

# shot-budget comparison at H34 STO-3G (Results)
bm = best[(best.name == 'H34') & (best.basis == 'STO-3G')].set_index(['method', 'shots']).frac_corr_pct
put('HthreefourStoLbase', f0(bm.loc[('LUCJ', 80_000)]))
put('HthreefourStoLmil', f0(bm.loc[('LUCJ', 1_000_000)]))
put('HthreefourStoDbase', f0(bm.loc[('dLUCJ', 80_000)]))
put('HthreefourStoDmil', f0(bm.loc[('dLUCJ', 1_000_000)]))

# beyond H42: largest recovery of any system, and of undecacene/dodecacene
big = best[best.name.isin(['H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene'])]
put('fracBeyondHfourtwoMax', f1(big.frac_corr_pct.max()))
put('fracUndecDodecMax', f1(best[best.name.isin(['undecacene', 'dodecacene'])].frac_corr_pct.max()))

# ---------------------------------------------------------------- post-processing budget, H42 STO-3G 10^6 LUCJ
h42 = c10[(c10.name == 'H42') & (c10.basis == 'STO-3G') & (c10.shots == 1_000_000)]
hl = h42[h42.method == 'LUCJ'].set_index('batches')
for nb, w in ((10, 'ten'), (15, 'fifteen'), (20, 'twenty'), (25, 'twentyfive'), (30, 'thirty')):
    put(f'HfourtwoKsweep{w}', f1(1e3 * (hl.loc[nb, 'E'] - hl.loc[nb, 'E_DMRG'])))
put('HfourtwoKsweepGain', f0(1e3 * (hl.loc[10, 'E'] - hl.loc[30, 'E'])))
st = pd.read_csv('manuscript_data/v2_log_stats.csv')
# only the reported runs (chains_v2.csv rows: v2 LUCJ, v3 dLUCJ where the signed-count rerun exists), as manuscript_numbers.py
KEYS = ['name', 'basis', 'method', 'backend', 'shots', 'version', 'spb', 'maxiter', 'batches']
st = st.merge(ch[KEYS].drop_duplicates(), on=KEYS)
st = st[(st.maxiter == 10) & (st.name == 'H42') & (st.basis == 'STO-3G') & (st.shots == 1_000_000)]
sl = st[st.method == 'LUCJ'].set_index('batches')
put('HfourtwoDimLo', sci(sl.dim_eff.loc[10]))
put('HfourtwoDimHi', sci(sl.dim_eff.loc[30]))
put('HfourtwoLastStepLo', f0(1e3 * sl.dE_last.min()))
put('HfourtwoLastStepHi', f0(1e3 * sl.dE_last.max()))
sd = st[st.method == 'dLUCJ']
put('HfourtwoDimDmax', f0(sd.dim_eff.max()))
hd = h42[h42.method == 'dLUCJ']
put('HfourtwoDspread', f0(1e3 * np.ptp(hd.E)))

# uniform 2N-bit control (tab:uniform_chains)
u = pd.read_csv('manuscript_data/uniform_control_dims.csv')
uf = lambda r, e: 100 * (refs.loc[(r['name'], r['basis']), 'E_HF'] - e) / (refs.loc[(r['name'], r['basis']), 'E_HF'] - refs.loc[(r['name'], r['basis']), 'E_best'])
u['f_hw'] = u.apply(lambda r: uf(r, r.hardware_E_min), axis=1)
u['f_un'] = u.apply(lambda r: uf(r, r.uniform_E_min), axis=1)
u34, u42 = u[u.name == 'H34'], u[u.name == 'H42'].set_index('batches')
put('uniHthreefourLo', f0(u34.f_un.min())); put('uniHthreefourHi', f0(u34.f_un.max()))
put('uniHthreefourHwLo', f0(u34.f_hw.min())); put('uniHthreefourHwHi', f0(u34.f_hw.max()))
for nb, w in ((10, 'ten'), (15, 'fifteen'), (20, 'twenty')):
    put(f'uniHfourtwo{w}', f1(u42.loc[nb, 'f_un']))
    put(f'uniHfourtwoHw{w}', f1(u42.loc[nb, 'f_hw']))
ratio = (u42.hardware_dim_eff / u42.uniform_dim_eff).dropna()
put('uniDimRatioLo', f1(ratio.min())); put('uniDimRatioHi', f1(ratio.max()))

# random strings with the correct electron numbers (tab:random_chains)
r = pd.read_excel('random_control_v3.xlsx', index_col=0)
r = r[r.MaxIter == 10]
rr = r.merge(refs[['E_HF', 'E_best']].reset_index(), left_on=['Name', 'Basis Set'], right_on=['name', 'basis'])
rr['f'] = 100 * (rr.E_HF - rr.Energy_random) / (rr.E_HF - rr.E_best)
put('randHzsixMax', f'{rr[rr.Name == "H26"].f.max():.2f}')
put('randHthreefourMax', f'{rr[rr.Name == "H34"].f.max():.3f}')

# ---------------------------------------------------------------- raw counts (counts_diagnostics.csv)
dg = pd.read_csv('counts_diagnostics.csv')
dg = dg[dg.basis == 'STO-3G']
# same device selection as manuscript_numbers.py: 8x10^4 LUCJ on ibm_quebec, dLUCJ on ibm_pittsburgh; 10^6 LUCJ on
# ibm_pittsburgh, dLUCJ on ibm_aachen
DEV = {('LUCJ', 80_000): 'ibm_quebec', ('dLUCJ', 80_000): 'ibm_pittsburgh', ('LUCJ', 1_000_000): 'ibm_pittsburgh', ('dLUCJ', 1_000_000): 'ibm_aachen'}
dg = dg[[DEV.get((m, n)) == b for m, n, b in zip(dg.method, dg.shots, dg.backend)]].set_index(['name', 'method', 'shots'])
assert dg.index.is_unique
put('mexcHfourtwoL', f'{dg.loc[("H42", "LUCJ", 80_000), "mean_excitation"]:.2f}')
put('mexcHfourtwoR', f'{dg.loc[("H42", "LUCJ", 80_000), "mean_excitation_random"]:.2f}')
put('mexcHfourtwoLmil', f'{dg.loc[("H42", "LUCJ", 1_000_000), "mean_excitation"]:.2f}')
put('mexcHthreefourLmil', f'{dg.loc[("H34", "LUCJ", 1_000_000), "mean_excitation"]:.2f}')
put('mexcHthreefourR', f'{dg.loc[("H34", "LUCJ", 1_000_000), "mean_excitation_random"]:.2f}')
nse = min((x.mean_excitation_random - x.mean_excitation) / x.mean_excitation_se
          for x in (dg.loc[("H42", "LUCJ", 1_000_000)], dg.loc[("H34", "LUCJ", 1_000_000)]))
put('mexcShiftSE', f'{int(np.floor(nse / 10) * 10)}')                    # "more than N standard errors"
for m, t in (('dLUCJ', 'D'), ('LUCJ', 'L')):
    x = dg.loc[('H34', m, 1_000_000)]
    put(f'nsingHthreefour{t}mil', f'{int(x.singles_found)}')
    put(f'ndblHthreefour{t}mil', f'{int(x.doubles_found)}')

# per-sector diagnostics (tab:sector_diag)
s = pd.read_csv('manuscript_data/sector_diagnostics.csv')
s = s[s.name == 'H34']
for m, t in (('dLUCJ', 'D'), ('LUCJ', 'L')):
    x = s[s.method == m]
    ex = pd.concat([x.alpha_mean_exc, x.beta_mean_exc])
    va = pd.concat([x.alpha_valid_pct, x.beta_valid_pct])
    put(f'secExc{t}lo', f1(ex.min())); put(f'secExc{t}hi', f1(ex.max()))
    put(f'secValid{t}lo', f1(va.min())); put(f'secValid{t}hi', f1(va.max()))
put('secExcR', f1(s.mean_exc_random.iloc[0]))

# ---------------------------------------------------------------- per-sector ESP (lucj_sector_esp.csv)
e = pd.read_csv('manuscript_data/lucj_sector_esp.csv').set_index('file')
x = e.loc['80000_H34_STO-3G_L1_real_ibm_pittsburgh_LUCJ']
put('czConeHthreefour', f'{int(x.cz_alpha_cone):,}'.replace(',', '{,}'))
put('czTotHthreefourP', f'{int(x.cz_total):,}'.replace(',', '{,}'))
put('espSecHthreefourA', sci(x.esp_alpha))
put('espSecHthreefourB', sci(x.esp_beta))
import circuit_tables as ctab   # noqa: E402  (half-circuit ESP, same function as tab:qpu_calibration)
cal = pd.read_csv('manuscript_data/qpu_calibration.csv').set_index('file')
stem = '80000_H34_STO-3G_L1_real_ibm_pittsburgh_dLUCJ'
put('espHalfHthreefourP', sci(ctab.esp(json.load(open(f'H34/STO-3G/L1/{stem}_meta.json')), 'dLUCJ', cal.loc[stem])))

# ---------------------------------------------------------------- sampling overhead kappa^2 (dLUCJ meta files)
def kappas(pattern):
    return [json.load(open(f))['overhead'] for f in glob.glob(pattern)]


kd = kappas('*/*/L*/10000_*_real_ibm_aachen_dLUCJ_meta.json')
kh = [k for n in ('H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50') for k in kappas(f'{n}/*/L1/80000_{n}_*_real_ibm_pittsburgh_dLUCJ_meta.json')]
ka = [k for n in ('undecacene', 'dodecacene', 'icosacene', 'henicosacene') for k in kappas(f'{n}/*/L1/80000_{n}_*_real_ibm_pittsburgh_dLUCJ_meta.json')]
for w, k in (('Dia', kd), ('Chain', kh), ('Acene', ka)):
    put(f'kappa{w}Lo', f'{min(k):.2f}'); put(f'kappa{w}Hi', f'{max(k):.2f}')
put('kappaHfiftyApprox', f1(json.load(open('H50/STO-3G/L1/80000_H50_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_meta.json'))['overhead']))
mh = json.load(open('henicosacene/STO-3G/L1/80000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_meta.json'))
put('gHenicApprox', sci(mh['two_qubit_count_alpha'], 0))

# kappa^2 plateau of the chains per basis set (H26-H50) and the g_alpha ~ a N^2 fit over all three basis sets, both
# parsed from the generated tab_chain_circuits.tex (columns: name, basis, LUCJ N_q, LUCJ 2Q gates, g_alpha, kappa^2, ...)
cc = []
for l in open('manuscript_tables/tab_chain_circuits.tex'):
    m_ = re.match(r'H\$_\{(\d+)\}\$ & (\S+) & .*?& .*?& (\d+) & ([\d.]+) &', l)
    if m_:
        cc.append(dict(N=int(m_.group(1)), basis=m_.group(2), g=int(m_.group(3)), k=float(m_.group(4))))
cc = pd.DataFrame(cc)
pl = cc[cc.N >= 26]
for b, w in (('STO-3G', 'Sto'), ('cc-pVDZ', 'Dz'), ('cc-pVTZ', 'Tz')):
    lo, hi = pl[pl.basis == b].k.min(), pl[pl.basis == b].k.max()
    put(f'kappaPlateau{w}', f'{lo:.2f}' if lo == hi else f'{lo:.2f}--{hi:.2f}')
a_all = float((pl.g * pl.N ** 2).sum() / (pl.N ** 4).sum())               # least squares through the origin
put('gcoefAll', f'{a_all:.2f}')
put('gfitresidAll', f'{100 * np.max(np.abs(pl.g / (a_all * pl.N ** 2) - 1)):.0f}')

# diatomic depth comparison, parsed from the generated tab_diatomic_circuits.tex (columns: 2Q depth, 2Q gates, g_a/g_b, D_a)
rows = [l for l in open('manuscript_tables/tab_diatomic_circuits.tex') if l.count('&') == 11 and not l.startswith('Name')]
deeper = more = 0
for l in rows:
    c = [x.strip() for x in l.split('&')]
    d2, g2, gab, da = int(c[5]), int(c[6]), c[7], int(c[8])
    ga = max(int(v) for v in re.findall(r'\d+', gab))
    deeper += da > d2
    more += ga > g2
put('ndiaDeeper', f'{deeper}')
put('ndiaMoreGates', f'{more}')
put('ndiaCircuits', f'{len(rows)}')

# ---------------------------------------------------------------- Tequila gate counts (ansatz_counts_tequila.csv)
t = pd.read_csv('manuscript_data/ansatz_counts_tequila.csv').set_index(['ansatz', 'N'])
put('upccdCutsFifty', f'{int(t.loc[("UpCCD", 50), "cuts"])}')              # exponent of 9^n
put('upccdCutsFiftyc', f'{int(t.loc[("UpCCD", 50), "cuts"]):,}')
put('upccdGatesFifty', f'{int(t.loc[("UpCCD", 50), "two_qubit"]):,}')
put('upccdPairsFifty', f'{int(t.loc[("UpCCD", 50), "params"])}')
put('spagsCutsFifty', f'{int(t.loc[("SPA+GS", 50), "cuts"])}')
put('upccgsdCutsFifty', f'{int(t.loc[("UpCCGSD", 50), "cuts"])}')
put('uccsdCutsEighteen', f'{int(t.loc[("UCCSD", 18), "cuts"])}')

with open('manuscript_tables/numbers_text.tex', 'w') as f:
    for k, v in M.items():
        f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
print(len(M), 'macros written')
