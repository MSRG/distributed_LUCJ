"""Analysis of the diatomic dLUCJ reruns on the signed counts (2026-12-01, "v3").

Stage 1 (metrics, ~minutes): one row per (molecule, basis, L) with
  * energies: dLUCJ PySCF old (unsigned counts, alpha/beta swapped for open shells) and v3 (signed counts),
    Fulqrum old and v3 (closed shells), LUCJ PySCF, the random-string control, exact FCI and the solver ceiling;
  * QPD statistics of the signed recombination (qpd_signed_summary.csv);
  * how close each measured distribution is to the exact ground state |c_FCI|^2: weight on strings with the
    right (n_alpha, n_beta), classical fidelity (sum_i sqrt(p_i q_i))^2, total-variation distance, and the
    share of the FCI weight that the measured strings cover. Distributions: dLUCJ signed with clip and abs
    weights, dLUCJ old counts exactly as the old runs used them, dLUCJ old counts with the halves put back
    in order, and LUCJ.
Stage 2 (figures + local HTML report): experiments/manuscript_figures/diatomic_v3_*.{pdf,png} and
experiments/diatomic_v3_report.html (self-contained, images embedded).

    python diatomic_v3_analysis.py [--data <experiments dir with the run files>] [--workers 8] [--report-only]
"""
import argparse
import base64
import io
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
warnings.filterwarnings('ignore')

OUT_CSV = 'manuscript_data/diatomic_v3_analysis.csv'
SPIN = {0: 'singlet', 1: 'doublet', 2: 'triplet'}
BASES = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']


# ------------------------------------------------------------------ stage 1
def read_txt_energy(path):
    if not os.path.exists(path):
        return np.nan, np.nan
    lines = open(path).read().split()
    return float(lines[-1].strip("[]'")), float(lines[-2])


def fci_vector(fcidump):
    """Lowest target-spin FCI state (same selection as diatomic_control.exact_fci), as |c|^2 on (ia, ib)."""
    from pyscf import fci
    from pyscf.tools import fcidump as fd
    d = fd.read(fcidump, verbose=False)
    norb, nelec, ms2 = d['NORB'], d['NELEC'], d['MS2']
    na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
    s = ms2 / 2
    ndet = fci.cistring.num_strings(norb, na) * fci.cistring.num_strings(norb, nb)
    solver = fci.direct_spin1.FCI()
    solver.max_cycle, solver.conv_tol = 500, 1e-12
    es, cs = solver.kernel(d['H1'], d['H2'], norb, (na, nb), ecore=d['ECORE'], nroots=min(40, ndet))
    es, cs = np.atleast_1d(es), cs if isinstance(cs, list) else [cs]
    ok = [(e, c) for e, c in zip(es, cs) if abs(fci.spin_op.spin_square(c, norb, (na, nb))[0] - s * (s + 1)) < 1e-4]
    e, c = min(ok, key=lambda t: t[0])
    return float(e), np.asarray(c) ** 2, norb, na, nb


def distribution_metrics(bm, w, q, norb, na, nb):
    """bm: bool (n, 2 norb) beta|alpha rows, alpha rightmost; w: weights >= 0 (normalised here);
    q: |c_FCI|^2 on (alpha address, beta address)."""
    from pyscf.fci import cistring
    w = np.asarray(w, float)
    keep = w > 0
    bm, w = bm[keep], w[keep] / w[keep].sum()
    pw = 2 ** np.arange(norb)[::-1]
    a = bm[:, norb:].astype(np.int64) @ pw
    b = bm[:, :norb].astype(np.int64) @ pw
    sector = (bm[:, norb:].sum(1) == na) & (bm[:, :norb].sum(1) == nb)
    p = np.zeros_like(q)
    ia = cistring.strs2addr(norb, na, a[sector])
    ib = cistring.strs2addr(norb, nb, b[sector])
    np.add.at(p, (ia, ib), w[sector])
    mass = float(w[sector].sum())
    hf = (0, 0)
    return dict(sector_mass=mass,
                fidelity=float(np.sum(np.sqrt(p * q))) ** 2,
                tv=float(0.5 * (np.abs(p - q).sum() + (1 - mass))),
                fci_weight_covered=float(q[p > 0].sum()),
                p_hf=float(p[hf]), distinct=int(keep.sum()), distinct_in_sector=int(sector.sum()))


def one(row):
    from dlucj.generallucj import quasi_to_probabilities
    mol, basis, L = row['molecule'], row['basis'], int(row['layers'])
    folder = f'{mol}/{basis}/L{L}'
    d_stem = f'{folder}/10000_{mol}_{basis}_L{L}_real_ibm_aachen_dLUCJ'
    l_stem = f'{folder}/{mol}_{basis}_L{L}_real_ibm_quebec_LUCJ'
    out = dict(molecule=mol, basis=basis, layers=L, ms2=int(row['ms2']), norb=int(row['norb']),
               nelec=int(row['nelec']), fci_dim=int(row['fci_dim']), E_FCI=row['E_FCI'],
               E_ceiling=row['E_ceiling'], E_LUCJ=row['E_LUCJ'], sub_LUCJ=row['sub_LUCJ'],
               E_random=row['E_random'], sub_random=row['sub_random'])
    try:
        sfx = '_energy_10000spb_10maxiter_15batches_'
        out['E_dLUCJ_old'], out['sub_dLUCJ_old'] = read_txt_energy(f'{d_stem}{sfx}pyscf.txt')
        out['E_dLUCJ_v3'], out['sub_dLUCJ_v3'] = read_txt_energy(f'{d_stem}_v3{sfx}pyscf.txt')
        out['E_fulqrum_old'], out['sub_fulqrum_old'] = read_txt_energy(f'{d_stem}{sfx}fulqrum.txt')
        out['E_fulqrum_v3'], out['sub_fulqrum_v3'] = read_txt_energy(f'{d_stem}_v3_abs{sfx}fulqrum.txt')
        out['E_dice_old'], _ = read_txt_energy(f'{d_stem}{sfx}dice.txt')
        e, q, norb, na, nb = fci_vector(d_stem + '_FCIDUMP')
        out['E_FCI_check'] = e
        sg = np.load(d_stem + '_signed_counts.npz')
        old = np.load(d_stem + '_counts.npz')
        lu = np.load(l_stem + '_counts.npz')
        bm_old = old['bitstring_matrix_full'].astype(bool)
        dists = {
            'dlucj_abs': (sg['bitstring_matrix_full'].astype(bool), quasi_to_probabilities(sg['probs_arr_full'], 'abs')),
            'dlucj_clip': (sg['bitstring_matrix_full'].astype(bool), quasi_to_probabilities(sg['probs_arr_full'], 'clip')),
            'dlucj_old': (bm_old, quasi_to_probabilities(old['probs_arr_full'], 'clip')),
            'dlucj_old_unswapped': (np.concatenate([bm_old[:, norb:], bm_old[:, :norb]], axis=1),
                                    quasi_to_probabilities(old['probs_arr_full'], 'clip')),
            'lucj': (lu['bitstring_matrix_full'].astype(bool), lu['probs_arr_full']),
            'dlucj_uniform': (sg['bitstring_matrix_full'].astype(bool), np.ones(len(sg['probs_arr_full']))),
        }
        for k, (bm, w) in dists.items():
            for m, v in distribution_metrics(bm, w, q, norb, na, nb).items():
                out[f'{k}_{m}'] = v
        out['q_hf'] = float(q[0, 0])
        out['q_max'] = float(q.max())
    except Exception as ex:
        out['error'] = repr(ex)[:200]
    return out


def stage1(data, workers):
    os.chdir(data)
    ref = pd.read_csv('manuscript_data/diatomics.csv')
    with ProcessPoolExecutor(workers) as ex:
        rows = list(ex.map(one, [r for _, r in ref.iterrows()], chunksize=4))
    df = pd.DataFrame(rows)
    summ = pd.read_csv('manuscript_data/qpd_signed_summary.csv')
    summ = summ[summ.general_name.str.contains('_ibm_aachen_dLUCJ') & summ.general_name.str.startswith('10000_')]
    parts = summ.general_name.str.split('_')
    summ = summ.assign(molecule=parts.str[1], basis=parts.str[2], layers=parts.str[3].str[1:].astype(int))
    keep = ['n_subexp', 'n_subexp_with_negative_shots', 'distinct', 'neg_frac_unsigned', 'neg_frac_signed',
            'sign_changed_frac', 'tv_signed_vs_unsigned', 'signed_weight_sum_over_unsigned']
    df = df.merge(summ[['molecule', 'basis', 'layers'] + keep].rename(columns={'distinct': 'qpd_distinct'}),
                  on=['molecule', 'basis', 'layers'], how='left')
    for m in ('dLUCJ_old', 'dLUCJ_v3', 'LUCJ', 'random', 'fulqrum_old', 'fulqrum_v3', 'dice_old'):
        df[f'err_{m}_mEh'] = (df[f'E_{m}'] - df['E_FCI']) * 1e3
    df['dE_v3_old_mEh'] = (df['E_dLUCJ_v3'] - df['E_dLUCJ_old']) * 1e3
    df['dE_fulqrum_v3_old_mEh'] = (df['E_fulqrum_v3'] - df['E_fulqrum_old']) * 1e3
    df.to_csv(OUT_CSV, index=False)
    return df


# ------------------------------------------------------------------ stage 2
def figures(df):
    import matplotlib.pyplot as plt
    import uoft_style as st
    st.apply()
    figs = {}
    ok = df[df.get('error', pd.Series(index=df.index, dtype=object)).isna()].copy()
    spins = [0, 1, 2]
    jit = np.random.default_rng(0)

    def strip(ax, groups, labels, colors, ylabel, log=False, ref=None):
        for i, (g, c) in enumerate(zip(groups, colors)):
            g = np.asarray(g, float)
            g = g[np.isfinite(g)]
            ax.scatter(i + jit.uniform(-0.18, 0.18, len(g)), g, s=5, color=c, alpha=0.6, lw=0)
            if len(g):
                ax.hlines(np.median(g), i - 0.28, i + 0.28, color=st.INK, lw=1)
        ax.set_xticks(range(len(labels)), labels)
        ax.set_ylabel(ylabel)
        if log:
            ax.set_yscale('symlog', linthresh=1e-3)
        if ref is not None:
            ax.axhline(ref, color=st.GREY, lw=0.5, ls='--')

    # 1. what changed: v3 - old
    fig, axs = plt.subplots(1, 2, figsize=(st.W2, 2.2))
    strip(axs[0], [ok[ok.ms2 == s].dE_v3_old_mEh for s in spins], [SPIN[s] for s in spins],
          [st.BLUE, st.TEAL, st.PURPLE], r'$E_{\rm v3}-E_{\rm old}$ (m$E_h$), dLUCJ PySCF', log=True, ref=0)
    axs[0].set_title('dLUCJ energy change from the signed counts')
    lim = ok[['err_dLUCJ_old_mEh', 'err_dLUCJ_v3_mEh']].abs().max().max()
    for s, c in zip(spins, [st.BLUE, st.TEAL, st.PURPLE]):
        g = ok[ok.ms2 == s]
        axs[1].scatter(g.err_dLUCJ_old_mEh.clip(lower=1e-7), g.err_dLUCJ_v3_mEh.clip(lower=1e-7), s=6, color=c, label=SPIN[s], alpha=0.7, lw=0)
    axs[1].plot([1e-7, lim * 2], [1e-7, lim * 2], color=st.GREY, lw=0.5, ls='--')
    axs[1].set_xscale('log'); axs[1].set_yscale('log')
    axs[1].set_xlabel(r'old $E-E_{\rm FCI}$ (m$E_h$)'); axs[1].set_ylabel(r'v3 $E-E_{\rm FCI}$ (m$E_h$)')
    axs[1].legend(); axs[1].set_title('error before vs after (floored at 1e-7)')
    st.panel(axs[0], 'a'); st.panel(axs[1], 'b')
    figs['change'] = fig

    # 2. accuracy vs FCI by method, per spin
    fig, axs = plt.subplots(1, 3, figsize=(st.W2, 2.3), sharey=True)
    for ax, s in zip(axs, spins):
        g = ok[ok.ms2 == s]
        strip(ax, [g.err_LUCJ_mEh, g.err_dLUCJ_old_mEh, g.err_dLUCJ_v3_mEh, g.err_random_mEh, (g.E_ceiling - g.E_FCI) * 1e3],
              ['LUCJ', 'dLUCJ\nold', 'dLUCJ\nv3', 'random', 'ceiling'],
              [st.C_LUCJ, st.LIGHTBLUE, st.C_DLUCJ, st.C_RANDOM, st.C_REF], r'$E-E_{\rm FCI}$ (m$E_h$)' if s == 0 else '', log=True)
        ax.axhline(1.6, color=st.GREY, lw=0.5, ls=':')
        ax.set_title(f'{SPIN[s]}s (n={len(g)})')
    figs['accuracy'] = fig

    # 3. distance of the measured distribution from |c_FCI|^2
    # dLUCJ: old = unsigned counts as the old runs read them, fixed = same with the halves in order,
    # clip/abs = signed counts, unif = every signed string weighted equally
    keys = [('lucj', 'LUCJ', st.C_LUCJ), ('dlucj_old', 'old', st.LIGHTBLUE),
            ('dlucj_old_unswapped', 'fixed', st.TEAL), ('dlucj_clip', 'clip', st.RED),
            ('dlucj_abs', 'abs', st.MAGENTA), ('dlucj_uniform', 'unif', st.PURPLE)]
    fig, axs = plt.subplots(3, 3, figsize=(st.W2, 5.6), sharey='row')
    for j, s in enumerate(spins):
        g = ok[ok.ms2 == s]
        for i, (m, lab) in enumerate([('sector_mass', 'weight on correct\n' + r'($n_\alpha,n_\beta$)'),
                                      ('fidelity', r'fidelity with $|c_{\rm FCI}|^2$'),
                                      ('fci_weight_covered', 'FCI weight covered\nby measured strings')]):
            strip(axs[i, j], [g[f'{k}_{m}'] for k, _, _ in keys], [l for _, l, _ in keys], [c for _, _, c in keys],
                  lab if j == 0 else '')
            axs[i, j].tick_params(axis='x', labelsize=4.5)
        axs[0, j].set_title(f'{SPIN[s]}s')
    axs[2, 1].set_xlabel('dLUCJ: old = unsigned counts as used, fixed = halves reordered, clip/abs = signed, unif = equal weights', fontsize=5)
    figs['distributions'] = fig

    # 4. QPD sign statistics
    fig, axs = plt.subplots(1, 3, figsize=(st.W2, 2.2))
    for b, c in zip(BASES, [st.BLUE, st.TEAL, st.PURPLE, st.RED]):
        for L, mk in ((1, 'o'), (3, '^')):
            g = ok[(ok.basis == b) & (ok.layers == L)]
            axs[0].scatter(g.n_subexp, g.neg_frac_signed, s=6, color=c, marker=mk, alpha=0.7, lw=0, label=f'{b} L{L}')
            axs[1].scatter(g.n_subexp, g.tv_signed_vs_unsigned, s=6, color=c, marker=mk, alpha=0.7, lw=0)
            axs[2].scatter(g.qpd_distinct, g.sign_changed_frac, s=6, color=c, marker=mk, alpha=0.7, lw=0)
    axs[0].set_xlabel('QPD subexperiments'); axs[0].set_ylabel('share of strings with negative weight')
    axs[1].set_xlabel('QPD subexperiments'); axs[1].set_ylabel('TV(signed, unsigned)')
    axs[2].set_xlabel('distinct strings'); axs[2].set_ylabel('share of strings whose sign flips')
    axs[2].set_xscale('log')
    axs[0].legend(fontsize=4.5, ncol=2)
    for a, l in zip(axs, 'abc'):
        st.panel(a, l)
    figs['qpd'] = fig

    # 5. subspace and Fulqrum
    fig, axs = plt.subplots(1, 2, figsize=(st.W2, 2.2))
    for s, c in zip(spins, [st.BLUE, st.TEAL, st.PURPLE]):
        g = ok[ok.ms2 == s]
        axs[0].scatter(g.fci_dim, g.sub_dLUCJ_v3 / g.fci_dim, s=6, color=c, alpha=0.7, lw=0, label=SPIN[s])
    axs[0].set_xscale('log'); axs[0].set_xlabel('FCI dimension'); axs[0].set_ylabel('SQD subspace / FCI dimension (v3)')
    axs[0].legend()
    g = ok[ok.ms2 == 0]
    strip(axs[1], [g.dE_fulqrum_v3_old_mEh, g.err_fulqrum_v3_mEh, g.err_dLUCJ_v3_mEh],
          ['Fulqrum\nv3 − old', 'Fulqrum v3\n− FCI', 'PySCF v3\n− FCI'], [st.TEAL, st.RED, st.BLUE], 'm$E_h$', log=True, ref=0)
    axs[1].set_title('closed shells')
    st.panel(axs[0], 'a'); st.panel(axs[1], 'b')
    figs['subspace'] = fig
    return figs


def table_html(df, cols, fmt=None):
    return df[cols].to_html(index=False, float_format=fmt or (lambda x: f'{x:.4g}'), border=0, classes='t')


def report(df, data):
    import matplotlib.pyplot as plt
    import uoft_style as st
    os.chdir(data)
    figs = figures(df)
    imgs = {}
    for k, fig in figs.items():
        buf = io.BytesIO()
        fig.savefig(buf, format='png', dpi=200)
        imgs[k] = base64.b64encode(buf.getvalue()).decode()
        st.save(fig, f'diatomic_v3_{k}')
    ok = df[df.get('error', pd.Series(index=df.index, dtype=object)).isna()]
    n_err = len(df) - len(ok)
    by = ok.groupby('ms2')
    summary = pd.DataFrame({
        'spin': [SPIN[s] for s in by.groups],
        'cases': by.size().values,
        'v3 changed (>1 µEh)': by.dE_v3_old_mEh.apply(lambda x: int((x.abs() > 1e-3).sum())).values,
        'max |v3−old| mEh': by.dE_v3_old_mEh.apply(lambda x: x.abs().max()).values,
        'v3 at FCI (<1 µEh)': by.err_dLUCJ_v3_mEh.apply(lambda x: int((x < 1e-3).sum())).values,
        'v3 within 1.6 mEh': by.err_dLUCJ_v3_mEh.apply(lambda x: int((x < 1.6).sum())).values,
        'LUCJ within 1.6 mEh': by.err_LUCJ_mEh.apply(lambda x: int((x < 1.6).sum())).values,
        'random within 1.6 mEh': by.err_random_mEh.apply(lambda x: int((x < 1.6).sum())).values,
        'median sector mass old': by.dlucj_old_sector_mass.median().values,
        'median sector mass signed abs': by.dlucj_abs_sector_mass.median().values,
        'median fidelity LUCJ': by.lucj_fidelity.median().values,
        'median fidelity dLUCJ abs': by.dlucj_abs_fidelity.median().values,
        'median fidelity dLUCJ clip': by.dlucj_clip_fidelity.median().values,
        'median fidelity dLUCJ old': by.dlucj_old_fidelity.median().values,
    })
    changed = ok[ok.dE_v3_old_mEh.abs() > 1e-3].sort_values('dE_v3_old_mEh')
    basis_tab = ok.groupby(['basis', 'layers']).agg(
        cases=('ms2', 'size'), subexp=('n_subexp', 'median'), neg_frac=('neg_frac_signed', 'median'),
        tv_signed_unsigned=('tv_signed_vs_unsigned', 'median'), fid_LUCJ=('lucj_fidelity', 'median'),
        fid_dLUCJ_abs=('dlucj_abs_fidelity', 'median'), fid_dLUCJ_old=('dlucj_old_fidelity', 'median'),
        mass_dLUCJ_abs=('dlucj_abs_sector_mass', 'median'), mass_LUCJ=('lucj_sector_mass', 'median')).reset_index()
    basis_tab['basis'] = pd.Categorical(basis_tab.basis, BASES)
    basis_tab = basis_tab.sort_values(['basis', 'layers'])
    fcheck = float((ok.E_FCI_check - ok.E_FCI).abs().max())

    def img(k, cap):
        return f'<figure><img src="data:image/png;base64,{imgs[k]}" alt="{cap}"><figcaption>{cap}</figcaption></figure>'

    html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Diatomic v3 analysis</title>
<style>
:root{{--bg:#fff;--fg:#1a1a1a;--mut:#6b6b6b;--rule:#d9d9d9;--acc:#1E3765}}
@media (prefers-color-scheme:dark){{:root{{--bg:#15181d;--fg:#e6e6e6;--mut:#9aa0a6;--rule:#33373d;--acc:#6FC7EA}} img{{background:#fff}}}}
body{{background:var(--bg);color:var(--fg);font:15px/1.5 -apple-system,Segoe UI,Helvetica,Arial,sans-serif;margin:0 auto;max-width:1100px;padding:24px 16px}}
h1{{font-size:24px;margin:0 0 4px}} h2{{font-size:18px;margin:32px 0 8px;color:var(--acc)}} p.m{{color:var(--mut);margin-top:0}}
figure{{margin:12px 0}} img{{max-width:100%;border-radius:4px}} figcaption{{color:var(--mut);font-size:13px}}
.w{{overflow-x:auto}} table.t{{border-collapse:collapse;font-size:12px;font-variant-numeric:tabular-nums}}
table.t th,table.t td{{padding:3px 8px;border-bottom:1px solid var(--rule);text-align:right}} table.t th{{position:sticky;top:0;background:var(--bg)}}
ul{{padding-left:20px}}
</style></head><body>
<h1>Diatomic dLUCJ reruns on the signed counts</h1>
<p class="m">Generated by experiments/diatomic_v3_analysis.py from manuscript_data/diatomic_v3_analysis.csv. {len(ok)} cases ({n_err} failed).
PySCF solver, 10<sup>4</sup> samples per batch, 10 iterations, 15 batches, sqd_seed 12345; Fulqrum with abs weights.
The FCI vectors used here reproduce E<sub>FCI</sub> of diatomics.csv to {fcheck:.1e} E<sub>h</sub>.</p>

<h2>Summary by spin</h2><div class="w">{table_html(summary, list(summary.columns))}</div>
<ul>
<li>"sector mass" is the share of the (normalised) sampling weight on strings with the target n<sub>α</sub>, n<sub>β</sub>.
"old (as used)" is the old counts with the β|α halves swapped, which is what the old open-shell runs read.</li>
<li>"fidelity" is (Σ<sub>i</sub> √(p<sub>i</sub> q<sub>i</sub>))² between the measured distribution p and |c<sub>FCI</sub>|² of the target state. Weight outside the sector counts as loss.</li>
</ul>

<h2>1. What changed</h2>
{img('change', 'a: v3 − old dLUCJ PySCF energy per case. b: error with respect to FCI before and after.')}
<div class="w">{table_html(changed, ['molecule', 'basis', 'layers', 'ms2', 'E_dLUCJ_old', 'E_dLUCJ_v3', 'dE_v3_old_mEh', 'err_dLUCJ_old_mEh', 'err_dLUCJ_v3_mEh', 'sub_dLUCJ_old', 'sub_dLUCJ_v3', 'fci_dim'])}</div>

<h2>2. Accuracy against exact FCI</h2>
{img('accuracy', 'E − E_FCI per method and spin (symlog axis; dotted line 1.6 mEh). Ceiling = the same SQD solver given the complete string space.')}

<h2>3. How close the samples are to the ground state</h2>
{img('distributions', 'dLUCJ columns: old = the unsigned counts exactly as the old runs read them; fixed = the same counts with the halves in order; clip and abs = signed counts; unif = signed strings with equal weights. Rows: weight on the correct particle sector, fidelity with |c_FCI|², and the share of the FCI weight whose determinants were measured at least once. Columns: spin.')}
<div class="w">{table_html(basis_tab, list(basis_tab.columns))}</div>

<h2>4. QPD sign statistics</h2>
{img('qpd', 'a: share of distinct strings whose signed weight is negative. b: total-variation distance between the signed and unsigned recombinations. c: share of strings whose weight changes sign when the QPD sign is applied.')}

<h2>5. Subspace size and Fulqrum</h2>
{img('subspace', 'a: SQD subspace dimension of the v3 run over the FCI dimension. b: closed shells, Fulqrum v3 (abs weights) against the old Fulqrum run and against FCI, next to PySCF v3.')}

<h2>All cases</h2>
<div class="w">{table_html(ok.sort_values(['ms2', 'molecule', 'basis', 'layers']), ['molecule', 'basis', 'layers', 'ms2', 'fci_dim', 'n_subexp', 'neg_frac_signed', 'err_LUCJ_mEh', 'err_dLUCJ_old_mEh', 'err_dLUCJ_v3_mEh', 'err_random_mEh', 'err_fulqrum_v3_mEh', 'lucj_fidelity', 'dlucj_old_fidelity', 'dlucj_abs_fidelity', 'dlucj_clip_fidelity', 'dlucj_abs_sector_mass', 'dlucj_old_sector_mass'])}</div>
</body></html>"""
    open('diatomic_v3_report.html', 'w').write(html)
    return summary, changed, basis_tab


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', default=HERE)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--report-only', action='store_true')
    a = ap.parse_args()
    sys.path.insert(0, HERE)
    data = os.path.abspath(a.data)
    df = pd.read_csv(os.path.join(data, OUT_CSV)) if a.report_only else stage1(data, a.workers)
    summary, changed, basis_tab = report(df, data)
    pd.set_option('display.width', 250)
    print(summary.round(4).to_string(index=False))
    print(changed[['molecule', 'basis', 'layers', 'ms2', 'dE_v3_old_mEh', 'err_dLUCJ_old_mEh', 'err_dLUCJ_v3_mEh']].round(4).to_string(index=False))
    print(basis_tab.round(3).to_string(index=False))
