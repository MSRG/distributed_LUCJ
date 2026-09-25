"""Numbers quoted in the manuscript text, computed from the result tables (writes manuscript_tables/numbers.tex).

    python manuscript_numbers.py
Run diatomic_control.py and manuscript_data.py first.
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
for k, tag in (('LUCJ', 'L'), ('dLUCJ', 'D'), ('random', 'R')):
    dev = np.abs(d['E_' + k] - d.E_ceiling)
    put(f'ndia{tag}within', f'{100 * np.mean(dev < 1.6e-3):.0f}')
    put(f'ndia{tag}exact', f'{100 * np.mean(dev < 1e-6):.0f}')
    put(f'ndia{tag}full', f'{100 * np.mean(d["sub_" + k] >= 0.999 * d.fci_dim):.0f}')
gap = (d.E_ceiling - d.E_FCI) * 1e3
op = d.ms2 > 0
put('ndiaCeilExact', f'{100 * np.mean(np.abs(gap) < 1e-3):.0f}')
put('ndiaOpenN', f'{int(op.sum())}')
put('ndiaOpenMiss', f'{int((gap[op] > 1e-3).sum())}')
put('ndiaMissLo', f'{gap[op][gap[op] > 1e-3].min():.0f}')
put('ndiaMissHi', f'{gap[op][gap[op] > 1e-3].max():.0f}')
put('ndiaMolecules', '35')

ch = pd.read_csv('manuscript_data/chains.csv')
best = ch.loc[ch.groupby(['name', 'basis', 'method', 'shots']).E.idxmin()]


def rng(name, method, shots):
    x = best[(best.name == name) & (best.method == method) & (best.shots == shots)].frac_corr_pct.clip(lower=0)
    return x.min(), x.max()


WORD = {'H26': 'Hzsix', 'H34': 'Hthreefour', 'H42': 'Hfourtwo', 'H50': 'Hfifty'}
for name in ('H26', 'H34', 'H42', 'H50'):
    for shots, tag in ((10_000, 'a'), (80_000, 'b')):
        lo, hi = rng(name, 'LUCJ', shots)
        put(f'{WORD[name]}{tag}lo', f'{lo:.0f}' if hi > 5 else f'{lo:.1f}')
        put(f'{WORD[name]}{tag}hi', f'{hi:.0f}' if hi > 5 else f'{hi:.1f}')
    lo, hi = rng(name, 'dLUCJ', 80_000)                      # dLUCJ on ibm_pittsburgh, 8x10^4 shots
    put(f'{WORD[name]}dlo', f'{lo:.0f}' if hi > 5 else f'{lo:.1f}')
    put(f'{WORD[name]}dhi', f'{hi:.0f}' if hi > 5 else f'{hi:.1f}')
lo = min(rng(n_, 'LUCJ', 10_000)[0] for n_ in ('H18',))
put('Hteenmin', f'{lo:.0f}')
t = pd.read_csv('manuscript_data/shot_scaling_matched.csv')
med = t.groupby('name')[['pct_1e4', 'pct_8e4']].median()
for name in ('H26', 'H34', 'H42'):
    put(f'{WORD[name]}ma', f'{max(med.loc[name, "pct_1e4"], 0):.0f}' if name == 'H26' else f'{max(med.loc[name, "pct_1e4"], 0):.1f}')
    put(f'{WORD[name]}mb', f'{med.loc[name, "pct_8e4"]:.0f}' if name == 'H26' else f'{med.loc[name, "pct_8e4"]:.1f}')

dg = pd.read_csv('counts_diagnostics.csv')
dg = dg[(dg.basis == 'STO-3G')]
dg = dg[dg.backend == dg.method.map(cd.BACKEND)]
for name in ('H26', 'H34', 'H42'):
    for meth, tag in (('LUCJ', 'L'), ('dLUCJ', 'D')):
        r = dg[(dg.name == name) & (dg.method == meth)].iloc[0]
        put(f'nsing{WORD[name]}{tag}', f'{int(r.singles_found)}')
        put(f'nsingN{WORD[name]}', f'{int(r.n_singles)}')
        put(f'nsingPct{WORD[name]}{tag}', f'{100 * r.singles_found / r.n_singles:.1f}')
        put(f'nvalid{WORD[name]}{tag}', f'{r.valid_shots_pct:.2f}')
        put(f'nvalidR{WORD[name]}', f'{r.valid_random_pct:.2f}')
        put(f'ndbl{WORD[name]}{tag}', f'{int(r.doubles_found)}')
        put(f'ndblN{WORD[name]}', f'{int(r.n_doubles):,}')
with open('manuscript_tables/numbers.tex', 'w') as f:
    for k, v in M.items():
        f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
print(len(M), 'macros written')
print({k: v for k, v in list(M.items())[:12]})
