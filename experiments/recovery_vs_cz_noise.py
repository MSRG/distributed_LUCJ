"""Arno 11-27 point 7: fraction of the correlation energy recovered against the product of the whole-chip median
CZ error (calibration in effect at job time) and the executed CZ count, one point per LUCJ hardware run set.
dLUCJ is added once the v3 reruns are in (set METHODS to include it; its CZ count is one spin-sector circuit).

Inputs: manuscript_data/chains_v2.csv (lowest-energy batch setting per run set, 10 iterations),
manuscript_data/qpu_chip_calibration_chains.csv (cz_median_op), <name>/<basis>/L1/<stem>_meta.json (two_qubit_count).
Outputs: manuscript_data/recovery_vs_cz_noise.csv, manuscript_figures/recovery_vs_cz_noise.{pdf,png}."""
import os, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
METHODS = ['LUCJ']

ch = pd.read_csv('manuscript_data/chains_v2.csv')
ch = ch[(ch['maxiter'] == 10) & ch['method'].isin(METHODS)]
best = ch.loc[ch.groupby(['name', 'basis', 'method', 'backend', 'shots'])['E'].idxmin()]
cal = pd.read_csv('manuscript_data/qpu_chip_calibration_chains.csv').set_index('file')

rows = []
for _, r in best.iterrows():
    stem = f"{r['shots']}_{r['name']}_{r['basis']}_L1_real_{r['backend']}_{r['method']}"
    meta = f"{r['name']}/{r['basis']}/L1/{stem}_meta.json"
    if stem not in cal.index or not os.path.exists(meta):
        continue
    m = json.load(open(meta))
    ncz = m.get('two_qubit_count')
    if ncz is None:
        continue
    eps = float(cal.loc[stem, 'cz_median_op'])
    rows.append(dict(name=r['name'], basis=r['basis'], method=r['method'], backend=r['backend'], shots=int(r['shots']),
                     batches=int(r['batches']), recovery_pct=float(r['frac_corr_pct']), n_cz=int(ncz),
                     cz_median_op=eps, eps_x_ncz=eps * ncz))
df = pd.DataFrame(rows).sort_values(['shots', 'eps_x_ncz'])
df.to_csv('manuscript_data/recovery_vs_cz_noise.csv', index=False)
print(df.to_string(index=False))

fig, ax = plt.subplots(figsize=(3.4, 2.6), dpi=300)
style = {80_000: dict(marker='o', color='#2a6fdb', label=r'$8\times10^{4}$'),
         1_000_000: dict(marker='s', color='#d1495b', label=r'$10^{6}$')}
for shots, g in df.groupby('shots'):
    s = style[shots]
    ax.scatter(g['eps_x_ncz'], g['recovery_pct'], s=18, marker=s['marker'], color=s['color'], label=s['label'],
               edgecolors='white', linewidths=0.5, zorder=3)
ax.set_xlabel(r'median CZ error $\times$ CZ count')
ax.set_ylabel('correlation recovered (%)')
ax.set_ylim(-5, 105)
ax.grid(alpha=0.25, linewidth=0.5)
ax.legend(title='evaluations', fontsize=7, title_fontsize=7, frameon=False)
fig.tight_layout()
os.makedirs('manuscript_figures', exist_ok=True)
for ext in ('pdf', 'png'):
    fig.savefig(f'manuscript_figures/recovery_vs_cz_noise.{ext}')
print('wrote', len(df), 'points')
