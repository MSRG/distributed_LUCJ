"""Configuration counts from the hardware counts files, in the style of the JCTC LUCJ paper (ConfigsVsActiveSpaces.png).

    python config_counts.py            # (re)collect manuscript_data/config_counts.csv, then plot
    python config_counts.py --plot     # plot from the cached csv

Valid runs only (see counts_diagnostics.py / manuscript_data.py):
  diatomics   LUCJ  ibm_quebec  10^4 shots (no prefix)   L1, L3
              dLUCJ ibm_aachen  10^4 shots (10000_)      L1, L3
  H chains,   LUCJ  ibm_quebec  10^4 (no prefix) and 8x10^4 (80000_)
  polyacenes  LUCJ  ibm_pittsburgh 8x10^4 (80000_; H2-H18 and undecacene only)
              dLUCJ ibm_pittsburgh 8x10^4 (80000_)
The ibm_quebec dLUCJ runs (shot scaling applied incorrectly) and the 'default' backend duplicates are skipped.

Per counts file: unique bitstrings returned by the device, the post-selected ones (correct alpha and beta Hamming
weight), the SQD subspace spanned by the post-selected alpha/beta strings (product of unique strings; the union
of both spins for closed shells, as SQD symmetrizes), and both as a percentage of the FCI dimension.
"""
import glob
import os
import re
import sys
from math import comb

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
CSV = 'manuscript_data/config_counts.csv'
FIGDIR = 'GMJ_Figures/configs'
PAIRS = 'manuscript_data/config_counts_pairs.csv'
if '--out' in sys.argv:                           # write csvs and figures to one folder, e.g. GMJ_Figures/configs_v2_20261125
    FIGDIR = sys.argv[sys.argv.index('--out') + 1]
    CSV, PAIRS = f'{FIGDIR}/config_counts.csv', f'{FIGDIR}/config_counts_pairs.csv'

PAT = re.compile(r'(?:(\d+)_)?([A-Za-z0-9]+)_([A-Za-z0-9-]+)_L(\d)_real_(ibm_[a-z]+)_(d?LUCJ)_counts\.npz$')
ACENES = ['undecacene', 'dodecacene', 'icosacene', 'henicosacene']


def dataset(name):
    if re.fullmatch(r'H\d+', name):
        return 'H chains'
    return 'Polyacenes' if name in ACENES else 'Diatomics'


def valid_run(prefix, name, backend, method):
    if prefix == '1000000':                      # the plots only label 10^4 and 8x10^4 shots
        return False
    if dataset(name) == 'Diatomics':
        return (method, backend, prefix) in {('LUCJ', 'ibm_quebec', None), ('dLUCJ', 'ibm_aachen', '10000')}
    return (method, backend) in {('LUCJ', 'ibm_quebec'), ('LUCJ', 'ibm_pittsburgh'), ('dLUCJ', 'ibm_pittsburgh')} \
        and not (method == 'dLUCJ' and prefix is None)


def norb_nelec_ms2(d, n):
    for f in glob.glob(f'{d}/*FCIDUMP'):
        m = re.search(r'NORB=\s*(\d+),\s*NELEC=\s*(\d+),\s*MS2=\s*(\d+)', open(f).read(400))
        if m and int(m.group(1)) == n:
            return int(m.group(2)), int(m.group(3))
    return n, 0                                   # no FCIDUMP (icosacene): half-filled closed-shell pi space


def unique_rows(a):
    if len(a) == 0:
        return 0
    return len(np.unique(np.packbits(a, axis=1), axis=0))


def analyze(f):
    prefix, name, basis, layers, backend, method = PAT.search(os.path.basename(f)).groups()
    z = np.load(f)
    M = z['bitstring_matrix_full'].astype(bool)
    n = M.shape[1] // 2
    nelec, ms2 = norb_nelec_ms2(os.path.dirname(f), n)
    na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
    left, right = M[:, :n], M[:, n:]              # qiskit-addon-sqd: right half = alpha, left half = beta
    ok = (right.sum(1) == na) & (left.sum(1) == nb)
    if na == nb:
        ua = ub = unique_rows(np.vstack([right[ok], left[ok]]))
    else:
        ua, ub = unique_rows(right[ok]), unique_rows(left[ok])
    fci = comb(n, na) * comb(n, nb)
    return dict(dataset=dataset(name), name=name, basis=basis, layers=int(layers), method=method, backend=backend,
                shots=int(prefix) if prefix else 10_000, n_orb=n, n_elec=nelec, n_alpha=na, n_beta=nb,
                device=len(M), postselected=int(ok.sum()), unique_alpha=ua, unique_beta=ub,
                subspace=ua * ub, fci_dim=fci)


def collect():
    from joblib import Parallel, delayed
    files = []
    for f in sorted(glob.glob('*/*/L[13]/*_counts.npz')):
        m = PAT.search(os.path.basename(f))
        if m and valid_run(m.group(1), m.group(2), m.group(5), m.group(6)):
            files.append(f)
    print(len(files), 'counts files')
    df = pd.DataFrame(Parallel(n_jobs=6, verbose=1)(delayed(analyze)(f) for f in files))
    df['postselected_pct'] = 100 * df.postselected / df.device
    df['fci_coverage_pct'] = 100 * df.postselected / df.fci_dim
    df['subspace_coverage_pct'] = 100 * df.subspace / df.fci_dim
    df['random_valid_pct'] = 100 * df.apply(lambda r: comb(r.n_orb, r.n_alpha) * comb(r.n_orb, r.n_beta) / 4 ** r.n_orb, axis=1)
    os.makedirs(os.path.dirname(CSV), exist_ok=True)
    df.to_csv(CSV, index=False)
    return df


# ------------------------------------------------------------------------------------------------------------ plots
def plot(df):
    import matplotlib.pyplot as plt
    import seaborn as sns
    from matplotlib.lines import Line2D

    os.makedirs(FIGDIR, exist_ok=True)
    SIZE = 16
    for k in ('font', 'axes', 'legend', 'figure', 'xtick', 'ytick'):
        plt.rc(k, **({'size': SIZE} if k == 'font' else {'titlesize': SIZE, 'labelsize': SIZE} if k == 'axes'
                     else {'fontsize': SIZE} if k == 'legend' else {'titlesize': SIZE} if k == 'figure' else {'labelsize': SIZE}))
    cb = sns.color_palette('colorblind')
    df = df.copy()
    df['Active space'] = df.apply(lambda r: f'({r.n_elec}, {r.n_orb})', axis=1)
    df['Method'] = df.method
    df['Run'] = df.apply(lambda r: f"{r.method}, {r.backend.removeprefix('ibm_')}, "
                                   + ('$10^4$' if r.shots == 10_000 else r'$8{\times}10^4$'), axis=1)

    # 1. Diatomics: JCTC figure with the current data (rows: device / post-selected / FCI coverage; cols: basis)
    d = df[df.dataset == 'Diatomics'].sort_values(['n_orb', 'n_elec'])
    order = list(dict.fromkeys(d['Active space']))
    bases = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']
    rows = [('device', 'Unique Configurations\nfrom Device'), ('postselected', 'Post-Selected\nConfigurations'),
            ('fci_coverage_pct', 'FCI Coverage (%)'), ('subspace_coverage_pct', 'SQD Subspace\nFCI Coverage (%)')]
    fig, axes = plt.subplots(len(rows), len(bases), figsize=(24, 17), sharex=True, sharey='row')
    for j, b in enumerate(bases):
        s = d[d.basis == b].copy()
        s['Active space'] = pd.Categorical(s['Active space'], order, ordered=True)
        for i, (y, lab) in enumerate(rows):
            sns.lineplot(data=s, x='Active space', y=y, hue='layers', style='Method', style_order=['LUCJ', 'dLUCJ'],
                         hue_order=[1, 3], palette=cb[:2], markers=True, ax=axes[i, j], legend=False)
            axes[i, j].set_ylabel(lab if j == 0 else '')
        axes[0, j].set_title(f'Basis = {b}')
        axes[-1, j].tick_params(axis='x', rotation=90)
        axes[-1, j].set_xlabel(r'Active Spaces ($N_e$, $N_o$)')
    axes[2, 0].set_ylim(0, 100)
    axes[3, 0].set_ylim(0, 102)
    handles = [Line2D([], [], color='none', label='Layers')] + \
              [Line2D([], [], color=cb[k], label=str(l)) for k, l in enumerate([1, 3])] + \
              [Line2D([], [], color='none', label='Ansatz')] + \
              [Line2D([], [], color='k', ls=ls, marker=mk, label=m) for m, ls, mk in [('LUCJ', '-', 'o'), ('dLUCJ', '--', 'X')]]
    fig.legend(handles=handles, loc='center left', bbox_to_anchor=(0.89, 0.5), frameon=False)
    plt.tight_layout()
    fig.subplots_adjust(right=0.88)
    fig.savefig(f'{FIGDIR}/Diatomics_ConfigsVsActiveSpaces.png', dpi=300, bbox_inches='tight')
    plt.close(fig)

    # 2. H chains + polyacenes: same layout, one column per basis, runs as hue (L1 only)
    c = df[df.dataset != 'Diatomics'].copy()
    c['Active space'] = c.apply(lambda r: r['Active space'] if r.dataset == 'H chains'
                                else f"{r['name'][:-4]}. {r['Active space']}", axis=1)
    c = c.sort_values(['dataset', 'n_orb'])
    order = list(dict.fromkeys(c['Active space']))
    runs = ['LUCJ, quebec, $10^4$', r'LUCJ, quebec, $8{\times}10^4$', r'LUCJ, pittsburgh, $8{\times}10^4$',
            r'dLUCJ, pittsburgh, $8{\times}10^4$']
    pal = dict(zip(runs, [cb[9], cb[0], cb[2], cb[3]]))
    mk = dict(zip(runs, ['o', 'o', 's', 'X']))
    dash = dict(zip(runs, [(4, 2), '', (1, 1), '']))
    bases = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ']
    rows = [('device', 'Unique Configurations\nfrom Device'), ('postselected', 'Post-Selected\nConfigurations'),
            ('postselected_pct', 'Post-Selected /\nUnique (%)'), ('subspace_coverage_pct', 'SQD Subspace\nFCI Coverage (%)')]
    fig, axes = plt.subplots(len(rows), len(bases), figsize=(22, 17), sharex='col', sharey='row')
    for j, b in enumerate(bases):
        s = c[c.basis == b]
        xo = [a for a in order if a in set(s['Active space'])]
        s = s.assign(x=s['Active space'].map({a: k for k, a in enumerate(xo)}))
        for i, (y, lab) in enumerate(rows):
            ax = axes[i, j]
            for r in runs:
                for k, ds in enumerate(['H chains', 'Polyacenes']):      # no line joining chains to acenes
                    t = s[(s.Run == r) & (s.dataset == ds)].sort_values('x')
                    if len(t):
                        ax.plot(t.x, t[y], color=pal[r], marker=mk[r], ms=8, lw=2, dashes=dash[r] or (None, None),
                                label=r)
            if y == 'postselected_pct':
                for k, ds in enumerate(['H chains', 'Polyacenes']):
                    t = s[s.dataset == ds].drop_duplicates('x').sort_values('x')
                    ax.plot(t.x, t.random_valid_pct, color='0.4', ls=':', lw=2, label='uniformly random' if k == 0 else None)
            ax.set_ylabel(lab if j == 0 else '')
            ax.set_yscale('log')
            ax.set_xticks(range(len(xo)))
            ax.set_xticklabels(xo, rotation=90)
        axes[0, j].set_title(f'Basis = {b}')
        axes[-1, j].set_xlabel(r'Active Spaces ($N_e$, $N_o$)')
        # mark where the polyacenes start
        ac = s[s.dataset == 'Polyacenes']
        if len(ac):
            for ax in axes[:, j]:
                ax.axvspan(ac.x.min() - 0.5, ac.x.max() + 0.5, color='0.92', zorder=0)
            axes[0, j].text(ac.x.mean(), 0.04, 'polyacenes', transform=axes[0, j].get_xaxis_transform(),
                            ha='center', va='bottom', fontsize=13, color='0.35')
    h, l = axes[2, 0].get_legend_handles_labels()
    leg = dict(zip(l, h))                                          # one entry per run
    fig.legend(leg.values(), leg.keys(), loc='center left', bbox_to_anchor=(0.995, 0.5), frameon=False, title='Ansatz, backend, shots')
    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/HchainsPolyacenes_ConfigsVsActiveSpaces.png', dpi=300, bbox_inches='tight')
    plt.close(fig)

    # 3. dLUCJ vs LUCJ parity on the same system: post-selected configurations, every dataset
    pairs = []
    for key, g in df.groupby(['dataset', 'name', 'basis', 'layers']):
        dl = g[g.method == 'dLUCJ']
        for _, lu in g[(g.method == 'LUCJ') & g.shots.isin(dl.shots)].iterrows():   # shot-matched pairs only
            for _, dd in dl.iterrows():
                pairs.append(dict(zip(['dataset', 'name', 'basis', 'layers'], key),
                                  LUCJ=lu.postselected, dLUCJ=dd.postselected, n_orb=lu.n_orb,
                                  comp=f"LUCJ {lu.backend.removeprefix('ibm_')} "
                                       + ('$10^4$' if lu.shots == 10_000 else r'$8{\times}10^4$')
                                       + (f', L{key[3]}' if key[0] == 'Diatomics' else '')))
    p = pd.DataFrame(pairs)
    p.to_csv(PAIRS, index=False)
    p['panel'] = p.dataset.map({'Diatomics': 'Diatomics ($10^4$ shots)', 'H chains': r'H chains + polyacenes ($8{\times}10^4$ shots)',
                                'Polyacenes': r'H chains + polyacenes ($8{\times}10^4$ shots)'})
    p.loc[p.dataset == 'Polyacenes', 'basis'] = 'polyacene STO-3G'
    fig, axes = plt.subplots(1, 2, figsize=(15, 7))
    bmk = {'STO-3G': 'o', 'cc-pVDZ': 's', 'cc-pVTZ': '^', 'cc-pVQZ': 'D', 'polyacene STO-3G': 'P'}
    for ax, ds in zip(axes, p.panel.unique()):
        s = p[p.panel == ds]
        comps = sorted(s.comp.unique())
        for k, cp in enumerate(comps):
            for b, m in bmk.items():
                t = s[(s.comp == cp) & (s.basis == b)]
                if len(t):
                    ax.scatter(t.LUCJ, t.dLUCJ, color=cb[k], marker=m, s=110 if m == 'P' else 60, alpha=0.8, edgecolor='white', lw=0.5)
        lo, hi = max(0.8, min(s.LUCJ.min(), s.dLUCJ.min()) / 1.5), max(s.LUCJ.max(), s.dLUCJ.max()) * 1.5
        ax.plot([lo, hi], [lo, hi], color='0.4', ls='--', lw=1.5)
        ax.set(xscale='log', yscale='log', xlim=(lo, hi), ylim=(lo, hi), title=ds,
               xlabel='LUCJ post-selected configurations')
        above = (s.dLUCJ > s.LUCJ).mean() * 100
        ax.text(0.04, 0.96, f'dLUCJ > LUCJ in {above:.0f}% of {len(s)} pairs', transform=ax.transAxes, va='top', fontsize=13)
        ax.legend(handles=[Line2D([], [], color=cb[k], marker='o', ls='', ms=9, label=cp) for k, cp in enumerate(comps)]
                  + [Line2D([], [], color='0.3', marker=m, ls='', ms=9, label=b) for b, m in bmk.items() if b in set(s.basis)],
                  loc='lower right', fontsize=12, frameon=False)
    axes[0].set_ylabel('dLUCJ post-selected configurations')
    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/dLUCJ_vs_LUCJ_postselected_parity.png', dpi=300, bbox_inches='tight')
    plt.close(fig)

    # 4. Everything vs active-space size: post-selection yield relative to a uniformly random device
    fig, axes = plt.subplots(1, 2, figsize=(18, 7), sharex=True)
    df['enrich'] = df.postselected_pct / df.random_valid_pct
    style = {('Diatomics', 1): ('o', '-'), ('Diatomics', 3): ('s', '-'), ('H chains', 1): ('^', '-'), ('Polyacenes', 1): ('D', '-')}
    for (ds, L), (m, _) in style.items():
        for meth, col in (('LUCJ', cb[0]), ('dLUCJ', cb[3])):
            t = df[(df.dataset == ds) & (df.layers == L) & (df.method == meth)]
            lab = f'{meth}, {ds}' + (f' L{L}' if ds == 'Diatomics' else '')
            axes[0].scatter(2 * t.n_orb, t.postselected, marker=m, color=col, s=55, alpha=0.7, edgecolor='white', lw=0.5, label=lab)
            axes[1].scatter(2 * t.n_orb, t.enrich, marker=m, color=col, s=55, alpha=0.7, edgecolor='white', lw=0.5)
    axes[0].set(yscale='log', xscale='log', ylabel='Post-selected configurations', xlabel='Qubits ($2N_o$)')
    axes[1].axhline(1, color='0.4', ls=':', lw=2)
    axes[1].text(axes[1].get_xlim()[1] if False else 200, 1.15, 'uniformly random', ha='right', color='0.35', fontsize=13)
    axes[1].set(yscale='log', xscale='log', ylabel='Post-selection yield / random', xlabel='Qubits ($2N_o$)')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='center left', bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=13)
    plt.tight_layout()
    fig.savefig(f'{FIGDIR}/Postselection_vs_qubits_all.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('wrote figures to', FIGDIR)


if __name__ == '__main__':
    df = pd.read_csv(CSV) if '--plot' in sys.argv and os.path.exists(CSV) else collect()
    print(df.groupby(['dataset', 'method', 'backend', 'shots', 'layers']).size().to_string())
    plot(df)
