"""Figures for the manuscript, in the University of Toronto palette and Nature column widths.

    python manuscript_figures.py [fig2 fig3 ...]     # default: all; writes manuscript_figures/*.pdf and *.png

Data: manuscript_data/diatomics.csv (diatomic_control.py), manuscript_data/chains.csv (manuscript_data.py),
counts_diagnostics.csv / counts files, circuit metadata (resource_scaling_tables.py). Valid runs only.
"""
import math
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import counts_diagnostics as cd
import uoft_style as U

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
U.apply()
CHAINS = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50']
NORB = {c: int(c[1:]) for c in CHAINS}
ACENES = {'undecacene': 46, 'dodecacene': 50, 'icosacene': 82, 'henicosacene': 86}
BASES = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ']


# ------------------------------------------------------------------------------------------------ Figure 2: diatomics
def fig2():
    d = pd.read_csv('manuscript_data/diatomics.csv')
    d = d[d.E_random.notna()].copy()
    meth = [('LUCJ', 'LUCJ\nquebec', U.C_LUCJ), ('dLUCJ', 'dLUCJ\naachen', U.C_DLUCJ), ('random', 'Random\nstrings', U.C_RANDOM)]
    fig, ax = plt.subplots(1, 3, figsize=(U.W2, 58 * U.MM), gridspec_kw={'width_ratios': [1, 1.25, 1], 'wspace': 0.45})

    a = ax[0]
    w = 0.36
    for i, (k, lab, col) in enumerate(meth):
        dev = np.abs(d['E_' + k] - d.E_ceiling)
        for j, (thr, alpha) in enumerate(((1.6e-3, 1.0), (1e-6, 0.45))):
            v = 100 * np.mean(dev < thr)
            a.bar(i + (j - 0.5) * w, v, w * 0.92, color=col, alpha=alpha, lw=0)
            a.text(i + (j - 0.5) * w, v + 1.2, f'{v:.0f}', ha='center', va='bottom', fontsize=5.5)
    a.set_xticks(range(3)); a.set_xticklabels([m[1] for m in meth])
    a.set_ylim(0, 112); a.set_ylabel('Cases at the solver ceiling (%)')
    a.legend([plt.Rectangle((0, 0), 1, 1, color=U.GREY, alpha=al) for al in (1.0, 0.45)], ['within 1.6 mE$_h$', 'within 1 μE$_h$'],
             loc='upper center', fontsize=5.5, ncol=2, bbox_to_anchor=(0.5, 1.14), columnspacing=0.8, handlelength=1.0)
    U.panel(a, 'a', dx=-0.24)

    b = ax[1]
    for k, lab, col in meth:
        dev = np.clip(np.sort(np.abs(d['E_' + k] - d.E_ceiling) * 1e3), 1e-7, None)      # mEh
        b.step(dev, np.arange(1, len(dev) + 1) / len(dev), where='post', color=col, lw=1.1, label=lab.replace('\n', ' '))
    b.axvline(1.6, color=U.GREY, lw=0.6, ls=':')
    b.text(1.6 * 1.3, 0.52, 'chemical\naccuracy', fontsize=5.5, color=U.GREY, va='bottom')
    b.set_xscale('log'); b.set_xlim(1e-7, 20); b.set_ylim(0.5, 1.005)
    b.set_xlabel('|E − E$_{ceiling}$| (mE$_h$)'); b.set_ylabel('Cumulative fraction of cases')
    b.set_xticks([1e-6, 1e-4, 1e-2, 1]); b.set_xticklabels(['≤$10^{-6}$', '$10^{-4}$', '$10^{-2}$', '1'])
    b.legend(loc='lower right', fontsize=5.5, handlelength=1.4, bbox_to_anchor=(1.0, 0.12))
    U.panel(b, 'b', dx=-0.2)

    c = ax[2]
    for i_, (k, lab, col) in enumerate(meth):
        v = 100 * np.mean(d['sub_' + k] >= 0.999 * d.fci_dim)
        c.bar(i_, v, 0.62, color=col, lw=0)
        c.text(i_, v + 1.2, f'{v:.0f}', ha='center', va='bottom', fontsize=5.5)
    c.set_xticks(range(3)); c.set_xticklabels([m[1] for m in meth])
    c.set_ylim(0, 112); c.set_ylabel('Cases with the full FCI space\nin the subspace (%)')
    U.panel(c, 'c', dx=-0.26)
    U.save(fig, 'fig2_diatomics')
    print('fig2:', len(d), 'cases; within 1.6 mEh of the ceiling:',
          {k: round(float(100 * np.mean(np.abs(d['E_' + k] - d.E_ceiling) < 1.6e-3)), 1) for k, _, _ in meth},
          '| full FCI space sampled:', {k: round(float(100 * np.mean(d['sub_' + k] >= 0.999 * d.fci_dim)), 1) for k, _, _ in meth})


# ------------------------------------------------------------------------------------------------ Figure 3: chains and acenes
def fig3():
    ch = pd.read_csv('manuscript_data/chains.csv')
    best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]
    series = [('LUCJ', 10_000, U.C_LUCJ_LOW, 's', 'LUCJ, 10$^4$ shots'), ('LUCJ', 80_000, U.C_LUCJ, 'o', 'LUCJ, 8×10$^4$ shots'),
              ('dLUCJ', 80_000, U.C_DLUCJ, 'D', 'dLUCJ, 8×10$^4$ shots')]
    fig, ax = plt.subplots(1, 4, figsize=(U.W2, 58 * U.MM), gridspec_kw={'width_ratios': [1, 1, 1, 0.95], 'wspace': 0.3})
    x = np.array([NORB[c] for c in CHAINS])
    for i, basis in enumerate(BASES):
        a = ax[i]
        for meth, shots, col, mk, lab in series:
            s_ = best[(best.method == meth) & (best.shots == shots) & (best.basis == basis)].set_index('name').reindex(CHAINS)
            a.plot(x, s_.frac_corr_pct.clip(lower=0), color=col, marker=mk, ms=3.2, lw=0.9, mfc=col if shots == 80_000 else 'white', mew=0.8)
        a.axhline(100, color=U.GREY, lw=0.5, ls=':')
        a.set_xticks([2, 10, 18, 26, 34, 42, 50]); a.set_xlim(0, 53)
        a.set_ylim(-3, 108); a.set_xlabel('Orbitals (H chain)')
        a.set_title(basis, fontsize=6.5, pad=2)
        if i == 0:
            a.set_ylabel('Correlation energy recovered (%)')
        else:
            a.set_yticklabels([])
        U.panel(a, 'abc'[i], dx=-0.24 if i == 0 else -0.08)
    a = ax[3]
    names = list(ACENES)
    for j_, (meth, shots, col, mk, lab) in enumerate(series):
        s_ = best[(best.method == meth) & (best.shots == shots) & (best.basis == 'STO-3G') & best.name.isin(names)].set_index('name').reindex(names)
        a.plot(np.arange(4) + (j_ - 1) * 0.16, s_.frac_corr_pct.clip(lower=0), ls='none', marker=mk, ms=3.6,
               mfc=col if shots == 80_000 else 'white', mec=col, mew=0.9)
    a.set_xticks(range(4)); a.set_xticklabels([str(ACENES[n]) for n in names]); a.set_xlabel('Orbitals (polyacene)')
    a.set_xlim(-0.5, 3.5); a.set_ylim(-3, 108); a.set_yticklabels([]); a.axhline(100, color=U.GREY, lw=0.5, ls=':')
    a.text(0.5, 0.18, 'no correlation\nenergy recovered', transform=a.transAxes, ha='center', fontsize=5.5, color=U.GREY)
    a.set_title('STO-3G', fontsize=6.5, pad=2)
    U.panel(a, 'd', dx=-0.08)
    h = [plt.Line2D([0], [0], color=c, marker=m, mfc=c if sh == 80_000 else 'white', mec=c, mew=0.8, ms=3.5, lw=0.9) for _, sh, c, m, _ in series]
    fig.legend(h, [s_[4] for s_ in series], loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.1), fontsize=6)
    U.save(fig, 'fig3_chains')
    print('fig3 done')


# ------------------------------------------------------------------------------------------------ Figure 4: what is in the counts
def hf_signal(counts_file, n_orb, k):
    """Excitation-level histogram of the valid half-strings and HF single/double coverage."""
    z = np.load(counts_file, allow_pickle=True)
    M = z['bitstring_matrix_full']
    n = M.shape[1] // 2
    H = [M[:, :n], M[:, n:]]
    valid = (H[0].sum(1) == k) & (H[1].sum(1) == k)
    best = None
    for lo in (True, False):
        ex = [k - (h[:, :k] if lo else h[:, n - k:]).sum(1) for h in H]
        m = np.mean([np.abs(e[valid]).mean() for e in ex]) if valid.any() else np.inf
        if best is None or m < best[0]:
            best = (m, ex)
    e = np.concatenate([best[1][0][valid], best[1][1][valid]])
    return e, valid.mean()


def fig4():
    dg = pd.read_csv('counts_diagnostics.csv')
    if 'shots' not in dg:
        dg['shots'] = 80000
    dg = dg[(dg.basis == 'STO-3G')]
    dg = dg[dg.backend == dg.method.map(cd.BACKEND)]
    rows = []
    for name in ['H26', 'H34', 'H42', 'H50']:                             # earlier (10^4-shot) LUCJ runs
        f = f'{name}/STO-3G/L1/{name}_STO-3G_L1_real_ibm_quebec_LUCJ_counts.npz'
        if os.path.exists(f):
            o = cd.analyze(f)
            rows.append(dict(name=name, method='LUCJ', shots=10_000, singles_found=o['singles_found'], n_singles=o['n_singles'],
                             mean_excitation=o['mean_excitation'], mean_excitation_random=o['mean_excitation_random']))
    old = pd.DataFrame(rows)
    fig, ax = plt.subplots(1, 3, figsize=(U.W2, 58 * U.MM), gridspec_kw={'width_ratios': [1, 1, 1.1], 'wspace': 0.4})
    names = ['H26', 'H34', 'H42', 'H50']
    x = np.arange(len(names))
    a = ax[0]
    for meth, shots, col, mk, lab, src in (('LUCJ', 10_000, U.C_LUCJ_LOW, 's', 'LUCJ, 10$^4$', old), ('LUCJ', 80_000, U.C_LUCJ, 'o', 'LUCJ, 8×10$^4$', dg),
                                           ('dLUCJ', 80_000, U.C_DLUCJ, 'D', 'dLUCJ, 8×10$^4$', dg)):
        s = src[(src.method == meth) & (src.shots == shots)].set_index('name').reindex(names)
        a.plot(x, 100 * s.singles_found / s.n_singles, color=col, marker=mk, mfc=col if shots == 80_000 else 'white', mew=0.8, ms=3.3, label=lab)
    a.set_xticks(x); a.set_xticklabels([str(NORB[n]) for n in names]); a.set_xlabel('Orbitals (H chain, STO-3G)')
    a.set_ylabel('HF single excitations found (%)'); a.set_ylim(-2, 60)
    a.legend(loc='upper right', fontsize=5.5)
    U.panel(a, 'a', dx=-0.22)

    b = ax[1]
    for meth, shots, col, mk, lab, src in (('LUCJ', 10_000, U.C_LUCJ_LOW, 's', None, old), ('LUCJ', 80_000, U.C_LUCJ, 'o', None, dg), ('dLUCJ', 80_000, U.C_DLUCJ, 'D', None, dg)):
        s = src[(src.method == meth) & (src.shots == shots)].set_index('name').reindex(names)
        b.plot(x, 100 * (s.mean_excitation_random - s.mean_excitation) / s.mean_excitation_random, color=col, marker=mk,
               mfc=col if shots == 80_000 else 'white', mew=0.8, ms=3.3)
    b.axhline(0, color=U.GREY, lw=0.5, ls=':')
    b.set_xticks(x); b.set_xticklabels([str(NORB[n]) for n in names]); b.set_xlabel('Orbitals (H chain, STO-3G)')
    b.set_ylabel('Excitation level below random (%)')
    U.panel(b, 'b', dx=-0.22)

    c = ax[2]
    for name, col, ls in (('H26', U.C_DLUCJ, '-'), ('H42', U.GREY, '--')):
        f = f'{name}/STO-3G/L1/80000_{name}_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_counts.npz'
        n = NORB[name]; k = n // 2
        e, _ = hf_signal(f, n, k)
        levels = np.arange(0, k + 1)
        h = np.array([(e == l).mean() for l in levels])
        c.plot(levels, h, color=col, ls=ls, lw=1.1, marker='D', ms=2.3, label=f'dLUCJ, H$_{{{n}}}$')
        pmf = np.array([math.comb(k, l) * math.comb(n - k, l) / math.comb(n, k) for l in levels])
        c.plot(levels, pmf, color=col, ls=':', lw=0.8)
    c.set_yscale('log'); c.set_ylim(1e-4, 1.5); c.set_xlim(-0.3, 12); c.set_xticks(range(0, 13, 2))
    c.set_xlabel('Excitation level of valid strings'); c.set_ylabel('Fraction of valid strings')
    c.legend(loc='lower center', fontsize=5.5, bbox_to_anchor=(0.5, 0.0), handlelength=2.2)
    c.text(0.98, 0.98, 'dotted: uniformly\nrandom strings', transform=c.transAxes, ha='right', va='top', fontsize=5.5, color=U.GREY)
    U.panel(c, 'c', dx=-0.22)
    U.save(fig, 'fig4_counts')
    print('fig4 done')


# ------------------------------------------------------------------------------------------------ Figure 5: the noise wall
def fig5():
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        import resource_scaling_tables as R
    circ, ans, lo, hi = R.circ, R.ans, R.eps_lo, R.eps_hi
    S = float(circ.loc['H34', 'hw_half_80k'])
    fig, ax = plt.subplots(1, 3, figsize=(U.W2, 60 * U.MM), gridspec_kw={'wspace': 0.42})

    a = ax[0]
    Ns = [N for N in sorted(ans) if N >= 10]
    for name, col, mk in (('UCCSD', U.MAGENTA, 'v'), ('UpCCGSD', U.TEAL, '^'), ('SPA+GS', U.PURPLE, 'o'), ('UpCCD', U.GREEN, 's')):
        meas = [N for N in Ns if not ans[N][name]['extrapolated']]
        a.plot(meas, [ans[N][name]['cx'] for N in meas], color=col, marker=mk, ms=3, lw=0.9, label=name)
        ext = [meas[-1]] + [N for N in Ns if ans[N][name]['extrapolated']]
        if len(ext) > 1:                                  # UCCSD beyond N = 18: extrapolated (resource_scaling_tables.py)
            a.plot(ext, [ans[N][name]['cx'] for N in ext], color=col, lw=0.9, ls='--')
    a.plot(circ.N, circ.g_half, color=U.C_DLUCJ, marker='D', ms=3, lw=0, label='dLUCJ (per QPU)')
    m = circ.g_lucj.notna()
    a.plot(circ.N[m], circ.g_lucj[m], color=U.C_LUCJ, marker='o', ms=3, lw=0, label='LUCJ (monolithic)')
    a.axhspan(math.log(S) / hi, math.log(S) / lo, color=U.YELLOW, alpha=0.35, lw=0)
    a.text(105, math.log(S) / hi * 0.8, 'signal limit\nat 8×10$^4$ shots', fontsize=5.3, color=U.INK, va='top', ha='right')
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(8, 110); a.set_ylim(5e2, 1e9)
    a.set_xlabel('Spatial orbitals N'); a.set_ylabel('Two-qubit gates')
    a.set_xticks([10, 26, 50, 86]); a.set_xticklabels(['10', '26', '50', '86'])
    a.legend(loc='upper left', fontsize=5.3, ncol=1, handletextpad=0.4, labelspacing=0.25)
    U.panel(a, 'a', dx=-0.24)

    b = ax[1]
    N = np.linspace(20, 90, 200)
    coef = R.a_fit
    for eps, ls in ((lo, '-'), (hi, '-')):
        pass
    b.fill_between(N, np.exp(-hi * coef * N ** 2), np.exp(-lo * coef * N ** 2), color=U.C_DLUCJ, alpha=0.22, lw=0)
    b.plot(N, np.exp(-math.sqrt(lo * hi) * coef * N ** 2), color=U.C_DLUCJ, lw=1.0, label='dLUCJ, $g_\\alpha$ = %.2f N$^2$' % coef)
    b.axhline(1 / S, color=U.GREY, lw=0.6, ls='--')
    b.text(22, 1.3 / S, 'one clean shot in 8×10$^4$', fontsize=5.3, color=U.GREY, va='bottom')
    sig = {26: True, 34: True, 42: False, 50: False}
    for n_, yes in sig.items():
        g = circ.loc[f'H{n_}', 'g_half']
        b.plot(n_, math.exp(-math.sqrt(lo * hi) * g), marker='o' if yes else 'x', ms=3.6, color=U.C_DLUCJ, mfc=U.C_DLUCJ if yes else 'none', ls='none')
    b.plot([], [], 'o', color=U.C_DLUCJ, ms=3.2, label='HF singles found'); b.plot([], [], 'x', color=U.C_DLUCJ, ms=3.6, label='none found')
    b.set_yscale('log'); b.set_ylim(1e-30, 1.5); b.set_xlim(20, 90)
    b.set_xlabel('Spatial orbitals N'); b.set_ylabel('Error-free probability of a half circuit')
    b.legend(loc='lower left', fontsize=5.3, handletextpad=0.4, labelspacing=0.25)
    U.panel(b, 'b', dx=-0.26)

    c = ax[2]
    rate = 3121.0
    for eps, ls in ((lo, '-'), (hi, '-')):
        pass
    t_lo = 2 * 100 * np.exp(lo * coef * N ** 2) / rate
    t_hi = 2 * 100 * np.exp(hi * coef * N ** 2) / rate
    c.fill_between(N, t_lo, t_hi, color=U.C_DLUCJ, alpha=0.22, lw=0)
    c.plot(N, np.sqrt(t_lo * t_hi), color=U.C_DLUCJ, lw=1.0)
    for sec, lab in ((3600, '1 h'), (86400, '1 d'), (3.15e7, '1 yr'), (3.15e9, '100 yr')):
        c.axhline(sec, color=U.LIGHTGREY, lw=0.5)
        c.text(90.5, sec, lab, fontsize=5.3, color=U.GREY, va='center', ha='left')
    c.plot([34], [74], marker='*', ms=6, color=U.BLUE, ls='none', label='measured QPU time of the\n80k-shot H$_{34}$ run (74 s)')
    c.axvspan(78, 90, color=U.LIGHTGREY, alpha=0.35, lw=0)
    c.text(84, 2.5, 'monolithic:\n>156 qubits', fontsize=5.3, ha='center', color=U.GREY)
    c.set_yscale('log'); c.set_xlim(20, 90); c.set_ylim(1, 1e14)
    c.set_xlabel('Spatial orbitals N'); c.set_ylabel('QPU time for 100 clean samples per half (s)')
    c.legend(loc='upper left', fontsize=5.3, handletextpad=0.3, bbox_to_anchor=(0.0, 1.0))
    U.panel(c, 'c', dx=-0.26)
    U.save(fig, 'fig5_noise_wall')
    print('fig5 done: eps bracket %.3f-%.3f %%, g_alpha = %.3f N^2' % (100 * lo, 100 * hi, coef))


# ------------------------------------------------------------------------------------------------ Figure 1: schematic
def _box(ax, x, y, w, h, text, fc, ec=None, tc='white', fs=5.6, lw=0.6, style='round,pad=0.008,rounding_size=0.02'):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=style, fc=fc, ec=ec or fc, lw=lw, transform=ax.transAxes, clip_on=False))
    ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fs, color=tc, transform=ax.transAxes, linespacing=1.15)


def _arrow(ax, x0, y0, x1, y1, color=None, lw=0.7, rad=0.0):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), xycoords='axes fraction', textcoords='axes fraction',
                arrowprops=dict(arrowstyle='-|>', color=color or U.INK, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=5,
                                connectionstyle=f'arc3,rad={rad}'))


def fig1():
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        import resource_scaling_tables as R
    circ = R.circ
    fig = plt.figure(figsize=(U.W2, 66 * U.MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.0, 0.95], wspace=0.14, left=0.01, right=0.99, top=0.9, bottom=0.08)
    A, B, C = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for ax in (A, C):
        ax.axis('off')

    # ---- a: the ansatz and the cut
    A.set_xlim(0, 1); A.set_ylim(0, 1)
    ya = [0.80, 0.68, 0.56]; yb = [0.36, 0.24, 0.12]
    for y in ya + yb:
        A.plot([0.03, 0.97], [y, y], color=U.INK, lw=0.5, zorder=1)
    for y, lab in zip(ya + yb, ['0', '1', 'N−1'] * 2):
        A.text(0.0, y, lab, ha='right', va='center', fontsize=5.3, color=U.GREY)
    A.text(-0.04, 0.68, 'α', ha='right', va='center', fontsize=8, color=U.PURPLE, fontweight='bold')
    A.text(-0.04, 0.24, 'β', ha='right', va='center', fontsize=8, color=U.TEAL, fontweight='bold')
    def blocks(ys, col, sub):
        for x0, x1, lab in ((0.07, 0.23, 'e$^{K}$'), (0.27, 0.43, 'e$^{iJ_{%s}}$' % sub), (0.77, 0.93, 'e$^{-K}$')):
            A.add_patch(plt.Rectangle((x0, min(ys) - 0.045), x1 - x0, max(ys) - min(ys) + 0.09, fc=col, ec='none', zorder=2))
            A.text((x0 + x1) / 2, sum(ys) / 3, lab, ha='center', va='center', fontsize=6, color='white', zorder=3)
    blocks(ya, U.PURPLE, 'αα'); blocks(yb, U.TEAL, 'ββ')
    for i, (y1, y2) in enumerate(zip(ya, yb)):                                  # CP gates between alpha_i and beta_i
        x = 0.52 + 0.075 * i
        A.plot([x, x], [y1, y2], color=U.RED, lw=0.9, zorder=2)
        A.plot([x, x], [y1, y2], 'o', color=U.RED, ms=2.6, zorder=3)
    A.text(0.585, 0.885, 'e$^{iJ_{αβ}}$ = ∏ CP($θ_i$)', ha='center', fontsize=6, color=U.RED)
    A.plot([0.03, 0.97], [0.46, 0.46], color=U.RED, lw=0.9, ls=(0, (3, 2)), zorder=4)
    A.text(0.97, 0.475, 'QPD cut', ha='right', va='bottom', fontsize=6, color=U.RED, fontweight='bold')
    kap = circ.loc['H50', 'kappa2']
    A.text(0.5, 0.01, f'{int(circ.loc["H50", "cuts"])} cuts (H$_{{50}}$), sampling overhead κ$^2$ = {kap:.2f}', ha='center', fontsize=5.8, color=U.INK)
    A.text(0.5, 1.0, 'LUCJ ansatz, split at the α–β boundary', ha='center', va='bottom', fontsize=6.5, fontweight='bold')
    U.panel(A, 'a', dx=-0.05, dy=1.05)

    # ---- b: what distribution buys (measured circuit metadata)
    B.set_visible(False)
    b1 = fig.add_axes([0.445, 0.20, 0.13, 0.62]); b2 = fig.add_axes([0.63, 0.20, 0.13, 0.62])
    names = ['H34', 'H50']
    x = np.arange(2)
    for ax, key_m, key_d, ttl, ylab in ((b1, lambda n: 2 * int(circ.loc[n, 'N']), lambda n: int(circ.loc[n, 'N']), 'Qubits per circuit', ''),
                                        (b2, lambda n: circ.loc[n, 'g_lucj'], lambda n: circ.loc[n, 'g_half'], 'Two-qubit gates\nper circuit', '')):
        ax.bar(x - 0.19, [key_m(n) for n in names], 0.34, color=U.C_LUCJ, lw=0)
        ax.bar(x + 0.19, [key_d(n) for n in names], 0.34, color=U.C_DLUCJ, lw=0)
        ax.set_xticks(x); ax.set_xticklabels(['H$_{34}$', 'H$_{50}$']); ax.set_title(ttl, fontsize=6, pad=3)
        ax.tick_params(labelsize=5.5)
    b1.set_ylim(0, 115); b2.set_ylim(0, 14500)
    g = circ.loc['H50']
    gain = math.exp(0.003 * (g.g_lucj - g.g_half))
    b2.text(0.5, 0.97, f'×{gain:,.0f} more error-free\nshots at H$_{{50}}$ ($ε$ = 0.3%)', transform=b2.transAxes, ha='center', va='top', fontsize=5.2, color=U.INK)
    fig.text(0.585, 0.955, 'Distribution halves the qubits and\nshortens each circuit', ha='center', va='bottom', fontsize=6.5, fontweight='bold')
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=U.C_LUCJ), plt.Rectangle((0, 0), 1, 1, color=U.C_DLUCJ)], ['LUCJ (monolithic)', 'dLUCJ (per QPU)'],
               loc='lower center', ncol=2, bbox_to_anchor=(0.585, -0.04), fontsize=5.6, handlelength=1.0, columnspacing=1.0)
    fig.text(0.418, 0.93, 'b', fontsize=8, fontweight='bold', va='bottom')

    # ---- c: workflow
    C.set_xlim(0, 1); C.set_ylim(0, 1)
    C.text(0.5, 1.0, 'Distributed QCSC workflow', ha='center', va='bottom', fontsize=6.5, fontweight='bold')
    _box(C, 0.14, 0.86, 0.72, 0.09, 'CCSD → LUCJ parameters, cut $J_{αβ}$', U.LIGHTGREY, tc=U.INK)
    _box(C, 0.02, 0.66, 0.44, 0.13, 'QPU run\nα half', U.PURPLE)
    _box(C, 0.54, 0.66, 0.44, 0.13, 'QPU run\nβ half', U.TEAL)
    _box(C, 0.14, 0.47, 0.72, 0.10, 'recombine with quasi-\nprobabilities', U.LIGHTGREY, tc=U.INK)
    _box(C, 0.14, 0.30, 0.72, 0.10, 'configuration recovery,\nsubsampling', U.LIGHTGREY, tc=U.INK)
    _box(C, 0.14, 0.11, 0.72, 0.12, 'SQD diagonalisation\n(classical HPC)', U.BLUE)
    _arrow(C, 0.5, 0.86, 0.24, 0.79); _arrow(C, 0.5, 0.86, 0.76, 0.79)
    _arrow(C, 0.24, 0.66, 0.4, 0.57); _arrow(C, 0.76, 0.66, 0.6, 0.57)
    _arrow(C, 0.5, 0.47, 0.5, 0.40); _arrow(C, 0.5, 0.30, 0.5, 0.23)
    C.text(0.5, 0.03, 'here the two runs are sequential on one QPU', ha='center', fontsize=5.3, color=U.GREY)
    U.panel(C, 'c', dx=-0.02, dy=1.05)
    U.save(fig, 'fig1_overview')
    print('fig1 done')


# ------------------------------------------------------------------------------------------------ Extended Data
def ed1():
    t = pd.read_csv('manuscript_data/shot_scaling_matched.csv')
    fig, ax = plt.subplots(1, 2, figsize=(U.W2, 55 * U.MM), gridspec_kw={'wspace': 0.25})
    for a, name, letter in zip(ax, ['H26', 'H34'], 'ab'):
        s_ = t[t.name == name].copy()
        s_['key'] = s_.basis + '\n' + s_.spb.astype(str)
        s_ = s_.sort_values(['basis', 'spb'], key=lambda c: c.map({'STO-3G': 0, 'cc-pVDZ': 1, 'cc-pVTZ': 2}) if c.name == 'basis' else c)
        x = np.arange(len(s_))
        a.bar(x - 0.2, s_.pct_1e4.clip(lower=0), 0.38, color=U.C_LUCJ_LOW, lw=0, label='10$^4$ shots')
        a.bar(x + 0.2, s_.pct_8e4.clip(lower=0), 0.38, color=U.C_LUCJ, lw=0, label='8×10$^4$ shots')
        a.set_xticks(x); a.set_xticklabels([f"{b.replace('cc-pV', '').replace('STO-3G', 'STO')}\n{int(c)}" for b, c in zip(s_.basis, s_.spb)], fontsize=5.3)
        a.set_ylim(0, 100 if name == 'H26' else 10); a.set_title(name.replace('H', 'H$_{') + '}$', fontsize=6.5, pad=2)
        a.set_xlabel('Basis set, samples per batch')
        if letter == 'a':
            a.set_ylabel('Correlation energy recovered (%)'); a.legend(loc='upper left', fontsize=5.5)
        U.panel(a, letter, dx=-0.13)
    U.save(fig, 'ed1_matched_shots')
    print('ed1 done')


def ed2():
    d = pd.read_csv('manuscript_data/diatomics.csv')
    d = d[d.E_random.notna()].copy()
    d['gap'] = (d.E_ceiling - d.E_FCI) * 1e3
    d['mult'] = (d.ms2 + 1).map({1: 'singlet', 2: 'doublet', 3: 'triplet'})
    fig, ax = plt.subplots(1, 2, figsize=(U.W2, 55 * U.MM), gridspec_kw={'width_ratios': [1, 1.2], 'wspace': 0.3})
    a = ax[0]
    rng = np.random.default_rng(3)
    for i, m in enumerate(['singlet', 'doublet', 'triplet']):
        g = d[d.mult == m].gap
        a.plot(i + rng.uniform(-0.18, 0.18, len(g)), g.clip(lower=1e-6), 'o', ms=2.4, color=[U.GREEN, U.TEAL, U.PURPLE][i], mew=0, alpha=0.8)
        a.text(i, 3e2, f'{100 * np.mean(g < 1e-3):.0f}% exact', ha='center', fontsize=5.5, color=U.GREY)
    a.set_yscale('log'); a.set_ylim(1e-6, 1e3); a.set_xticks(range(3)); a.set_xticklabels(['singlet', 'doublet', 'triplet'])
    a.set_ylabel('Solver ceiling − exact FCI (mE$_h$)'); U.panel(a, 'a', dx=-0.24)
    b = ax[1]
    for m, col in (('singlet', U.GREEN), ('doublet', U.TEAL), ('triplet', U.PURPLE)):
        g = d[d.mult == m]
        b.plot(g.fci_dim, g.gap.clip(lower=1e-6), 'o', ms=2.4, color=col, mew=0, alpha=0.8, label=m)
    b.set_xscale('log'); b.set_yscale('log'); b.set_ylim(1e-6, 1e3); b.set_xlabel('FCI dimension'); b.set_yticklabels([])
    b.legend(loc='upper left', fontsize=5.5); U.panel(b, 'b', dx=-0.08)
    U.save(fig, 'ed2_solver_ceiling')
    print('ed2 done: open-shell cases where the solver misses the exact target-spin state:', int((d[d.ms2 > 0].gap > 1e-3).sum()), 'of', int((d.ms2 > 0).sum()))


def si_solvers():
    """Diatomic SQD energies from the PySCF, Dice and Fulqrum solvers against exact target-spin FCI (diatomic_solvers.py)."""
    d = pd.read_csv('manuscript_data/diatomic_solvers.csv')
    solvers = [('pyscf', 'PySCF'), ('dice', 'Dice'), ('fulqrum', 'Fulqrum')]
    methods = [('LUCJ', U.C_LUCJ, -0.17), ('dLUCJ', U.C_DLUCJ, 0.17)]
    fig, ax = plt.subplots(1, 3, figsize=(U.W2, 58 * U.MM), sharey=True, gridspec_kw={'wspace': 0.08})
    rng = np.random.default_rng(3)
    for k, (ms2, mult) in enumerate(((0, 'Singlet'), (1, 'Doublet'), (2, 'Triplet'))):
        a = ax[k]
        a.axhspan(-1.6, 1.6, color=U.LIGHTGREY, alpha=0.6, lw=0, zorder=0)
        a.axhline(0, color=U.GREY, lw=0.5, zorder=1)
        for i, (s, _) in enumerate(solvers):
            g = d[(d.ms2 == ms2) & (d.solver == s)]
            for m, col, off in methods:
                y = g[g.method == m].dev_mEh
                a.plot(i + off + rng.uniform(-0.1, 0.1, len(y)), y, 'o', ms=2.2, color=col, mew=0, alpha=0.75, zorder=2,
                       label=m if (k == 0 and i == 0) else None)
            a.text(i, 3e3, f'{100 * np.mean(np.abs(g.dev_mEh) < 1.6):.0f}%', ha='center', fontsize=5.5, color=U.GREY)
        a.set_yscale('symlog', linthresh=1e-2, linscale=0.6)
        a.set_ylim(-3e2, 1e4)
        a.set_xlim(-0.6, 2.6); a.set_xticks(range(3)); a.set_xticklabels([n for _, n in solvers])
        a.set_title(f'{mult} ({(d.ms2 == ms2).sum() // 3} runs)', fontsize=6.5)
        U.panel(a, 'abc'[k], dx=-0.2 if k == 0 else -0.06)
    ax[0].set_ylabel('E$_{SQD}$ − E$_{FCI}$ (mE$_h$)')
    ax[0].legend(loc='lower left', fontsize=5.5, handletextpad=0.2)
    U.save(fig, 'si_diatomic_solvers')
    print('si_solvers done')


if __name__ == '__main__':
    todo = sys.argv[1:] or ['fig1', 'fig2', 'fig3', 'fig4', 'fig5', 'ed1', 'ed2', 'si_solvers']
    for t in todo:
        globals()[t]()
