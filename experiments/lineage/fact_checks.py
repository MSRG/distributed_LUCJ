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

CLAIMS = [
    dict(id='lucj_h50_2q', source=H50_LUCJ_META,
         compute=lambda: f"{_json(H50_LUCJ_META, 'two_qubit_count'):,}",
         text='{value} for the monolithic LUCJ circuit'),
]
