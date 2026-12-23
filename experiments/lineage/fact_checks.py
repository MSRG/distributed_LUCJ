"""Hand-typed numbers in MANUSCRIPT.tex / SI.tex, each tied to the file that backs it. Read by verify_numbers.py.

Use this for every number typed into the text instead of coming from a macro or a generated table. Each entry:
  id       short name
  source   the file (relative to experiments/) the value comes from, shown in reports
  compute  function returning the value; it runs with experiments/ as the working directory
  text     the exact string expected in the manuscript (whitespace-normalised), with {value} where the number goes

If a claim fails, either the text is stale or the source changed: fix the manuscript or the source, never the check.
Prefer turning a hand-typed number into a generated macro (numbers.tex/macros.tex) over adding an entry here.
"""
import json


def _json(path, key):
    with open(path) as f:
        return json.load(f)[key]


H50_LUCJ_META = 'H50/STO-3G/L1/80000_H50_STO-3G_L1_real_ibm_quebec_LUCJ_meta.json'

def _words(n):
    return {0: 'no', 1: 'one', 2: 'two', 3: 'three'}.get(n, str(n))


def _dia(col):
    import pandas as pd
    d = pd.read_csv('manuscript_data/diatomics.csv')
    d = d[d.E_random.notna()]
    if col == 'acc':
        return int(((d.E_random - d.E_ceiling).abs() >= 1.6e-3).sum())
    return int((d.sub_random < 0.999 * d.fci_dim).sum())


def _mae_l3_tiny():
    import pandas as pd
    d = pd.read_csv('manuscript_data/diatomics.csv')
    d = d[d.E_random.notna() & (d.layers == 3) & d.basis.isin(['cc-pVDZ', 'cc-pVTZ'])]
    v = (1e3 * (d.E_LUCJ - d.E_dLUCJ).abs()).groupby(d.basis).mean()
    return 'below' if (v < 1e-10).all() else f'NOT below (max {v.max():.2g})'


def _rep_ten_sets():
    import pandas as pd
    x = pd.read_csv('duplicate_runs/index.csv')
    x = x[x.file.str.contains('/80000_H34_') & x.file.str.contains('_10batches') & ~x.file.str.contains('UNIFORM')]
    return _words(len(x)) if len(x) != 6 else 'six'


def _h34_min_dev():
    import pandas as pd
    c = pd.read_csv('manuscript_data/chains_v2.csv')
    h = c[(c.name == 'H34') & (c.maxiter == 10)]
    d = (1e3 * (h.E - h.E_ref)).groupby(h.basis).min()
    return f"{d['STO-3G']:.1f}, {d['cc-pVDZ']:.1f} and {d['cc-pVTZ']:.1f}"


def _dia_negstr():
    import pandas as pd
    q = pd.read_csv('manuscript_data/qpd_negative_weight.csv')
    d = q[q.group == 'diatomic']
    assert len(d) == 280, len(d)
    return f'{d.neg_strings_pct.min():.0f}--{d.neg_strings_pct.max():.0f}'


def _dia_kappa2(L):
    import glob, re
    import numpy as np
    import pandas as pd
    rows = []
    for f in glob.glob(f'*/*/L{L}/10000_*_real_ibm_aachen_dLUCJ_meta.json'):
        b = re.search(rf'_(STO-3G|cc-pV.Z)_L{L}_', f).group(1)
        c = np.asarray(json.load(open(f))['coefficients'], float)
        rows.append((b, np.abs(c).sum() ** 2))
    d = pd.DataFrame(rows, columns=['basis', 'k2'])
    assert len(d) == 140, len(d)
    return d.groupby('basis').k2.median(), d.k2.max()


def _kappa2_l1():
    m, _ = _dia_kappa2(1)
    return f"from {m['STO-3G']:.2f} (STO-3G) to {m['cc-pVQZ']:.2f} (cc-pVQZ)"


def _kappa2_l3():
    m, mx = _dia_kappa2(3)
    return f'{m.min():.2f}--{m.max():.2f} and a maximum of {mx:.2f}'


def _acene_cuts():
    import glob
    n = [json.load(open(f))['cuts'] for f in glob.glob('*acene/STO-3G/L1/*_real_ibm_*_dLUCJ_meta.json')]
    n = [len(x) if isinstance(x, list) else int(x) for x in n]
    return f'{min(n)}--{max(n)}'


def _h34_doubles():
    import pandas as pd
    d = pd.read_csv('counts_diagnostics.csv')
    h = d[(d.name == 'H34') & (d.method == 'LUCJ') & (d.shots == 80000) & (d.backend == 'ibm_quebec')]
    assert len(h) == 3 and (h.singles_found == 0).all(), h
    m = int(h.doubles_found.max())
    return {0: 'none', 1: 'at most one'}.get(m, f'up to {m}')


def _rep_big():
    import pandas as pd
    x = pd.read_csv('duplicate_runs/index.csv')
    x = x[x.file.str.contains('/1000000_H42_|/1000000_H50_')]
    assert len(x) == 4, len(x)
    return f'{1e3 * (x.min_energy_repo_previous - x.min_energy_cluster).abs().max():.1f}'


def _uni_ratio_h34():
    import pandas as pd
    u = pd.read_csv('manuscript_data/uniform_control_dims.csv')
    u = u[u.name == 'H34']
    r = u.hardware_dim_eff / u.uniform_dim_eff
    return f'{r.min():.1f}--{r.max():.1f}'


def _q_range():
    import glob, re
    q = {}
    for shots in ('80000', '1000000'):
        q[shots] = []
        for f in glob.glob(f'*/*/L1/{shots}_*_real_ibm_*_dLUCJ_meta.json'):
            top = f.split('/')[0]
            if top in ('H14', 'H16') or '_ibm_quebec_' in f or not (re.fullmatch(r'H\d+', top) or top.endswith('acene')):
                continue
            q[shots].append(len(json.load(open(f))['coefficients']))
    assert len(q['80000']) == 25, len(q['80000'])
    return f"$Q=10$--${max(q['80000'])}$ for the chains and polyacenes with $8\\times10^{{4}}$ evaluations and up to {max(q['1000000'])}" \
        if min(q['80000']) == 10 else f'Q min {min(q["80000"])}'


def _acene_lmin(run):
    """l_min (closest valid determinant with nonzero weight, Table S8) of the polyacene runs quoted in Results."""
    import pandas as pd
    d = pd.read_csv('counts_diagnostics.csv').set_index(['name', 'method', 'backend', 'shots'])
    v = lambda *k: int(d.loc[k, 'min_excitation_nz'])
    if run == 'ico_heni':
        return f"{v('icosacene', 'dLUCJ', 'ibm_pittsburgh', 80000)} and {v('henicosacene', 'dLUCJ', 'ibm_pittsburgh', 80000)}"
    if run == 'und_dod':
        return f"{v('undecacene', 'LUCJ', 'ibm_pittsburgh', 80000)} and {v('dodecacene', 'dLUCJ', 'ibm_pittsburgh', 80000)}"
    a, b = v('undecacene', 'dLUCJ', 'ibm_pittsburgh', 80000), v('undecacene', 'dLUCJ', 'ibm_pittsburgh', 1000000)
    return str(a) if a == b else f'{a} (8x10^4) / {b} (10^6)'


CLAIMS = [
    dict(id='mae_l3_tiny', source='manuscript_data/diatomics.csv', compute=_mae_l3_tiny,
         text=r'{value} $10^{{-10}}$\,m$E_{{\mathrm{{h}}}}$ for cc-pVDZ and cc-pVTZ'),
    dict(id='rep_ten_sets', source='duplicate_runs/index.csv', compute=_rep_ten_sets,
         text=r'for the {value} run sets with $n_{{\mathrm{{b}}}}=10$'),
    dict(id='random_dia_acc', source='manuscript_data/diatomics.csv',
         compute=lambda: _words(_dia('acc')), text=r'within chemical accuracy in all but {value} of the \ndiaN\ cases'),
    dict(id='random_dia_full', source='manuscript_data/diatomics.csv',
         compute=lambda: _words(_dia('full')), text=r'spans at least 99.9\% of the FCI space in all but {value} case'),
    dict(id='lucj_h50_2q', source=H50_LUCJ_META,
         compute=lambda: f"{_json(H50_LUCJ_META, 'two_qubit_count'):,}",
         text='{value} for the monolithic LUCJ circuit'),
    dict(id='h34_min_dev', source='manuscript_data/chains_v2.csv', compute=_h34_min_dev,
         text=r'from $E_{{\mathrm{{ref}}}}$ in each basis set ({value}\,m$E_{{\mathrm{{h}}}}$)'),
    dict(id='dia_negstr', source='manuscript_data/qpd_negative_weight.csv', compute=_dia_negstr,
         text=r'included, {value}\% of the distinct strings of a diatomic dLUCJ run'),
    dict(id='kappa2_l1', source='*/*/L1/10000_*_ibm_aachen_dLUCJ_meta.json', compute=_kappa2_l1,
         text=r'the median overhead decreases slightly with the size of the basis set, {value} for $L=1$'),
    dict(id='kappa2_l3', source='*/*/L3/10000_*_ibm_aachen_dLUCJ_meta.json', compute=_kappa2_l3,
         text=r'with medians of {value} for $L=3$'),
    dict(id='acene_cuts', source='*acene/STO-3G/L1/*_dLUCJ_meta.json', compute=_acene_cuts,
         text=r'The polyacenes, which require {value} cut gates'),
    dict(id='h34_doubles', source='counts_diagnostics.csv', compute=_h34_doubles,
         text=r'contain none of the 289 single excitations and {value} of the 18{{,}}496 same-spin double excitations'),
    dict(id='rep_big', source='duplicate_runs/index.csv', compute=_rep_big,
         text=r'by at most {value}\,m$E_{{\mathrm{{h}}}}$ for the four H$_{{42}}$ and H$_{{50}}$ run sets'),
    dict(id='uni_ratio_h34', source='manuscript_data/uniform_control_dims.csv', compute=_uni_ratio_h34,
         text=r'by a factor of {value} at H$_{{34}}$'),
    dict(id='q_range', source='*/*/L1/{80000,1000000}_*_dLUCJ_meta.json (chains, polyacenes)', compute=_q_range,
         text=r'({value} with $10^{{6}}$, depending on the system and basis set'),
    dict(id='acene_lmin_ico_heni', source='counts_diagnostics.csv (min_excitation_nz)', compute=lambda: _acene_lmin('ico_heni'),
         text=r'the closest valid sampled determinant lies {value} excitations ($\alpha$ plus $\beta$), respectively'),
    dict(id='acene_lmin_und_dod', source='counts_diagnostics.csv (min_excitation_nz)', compute=lambda: _acene_lmin('und_dod'),
         text=r'whose closest determinants lie {value} excitations away, respectively'),
    dict(id='acene_lmin_und_dlucj', source='counts_diagnostics.csv (min_excitation_nz)', compute=lambda: _acene_lmin('und_d'),
         text=r'The dLUCJ undecacene samples come closest, at {value} excitations.'),
]
