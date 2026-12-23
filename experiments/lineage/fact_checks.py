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
]
