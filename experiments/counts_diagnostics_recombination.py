"""Table S8 diagnostics before and after the dLUCJ per-shot recombination fix (f6df3020).

Runs counts_diagnostics.analyze on every dLUCJ counts file backed up in bak_counts_20261028/ (old, dict-order
recombination) and on the corrected file at the same path, plus the LUCJ file of the same system/shots (unaffected,
for reference). Writes counts_diagnostics_recombination.csv. Run from experiments/.
"""
import glob
import os
import re

import pandas as pd

import counts_diagnostics as cd

BAK = 'bak_counts_20261028'
_norb_nelec = cd._norb_nelec
cd._norb_nelec = lambda d: _norb_nelec(d[len(BAK) + 1:] if d.startswith(BAK + '/') else d)   # FCIDUMP lives next to the live file

rows = []
for old in sorted(glob.glob(f'{BAK}/*/*/L1/*_dLUCJ_counts.npz')):
    m = re.match(r'(\d+)_(\w+?)_([\w-]+)_L1_real_(ibm_[a-z]+)_dLUCJ_counts', os.path.basename(old))
    if not m or m.group(2) not in ('H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50', 'undecacene', 'dodecacene',
                                   'icosacene', 'henicosacene'):
        continue
    shots, name, basis, be = int(m.group(1)), m.group(2), m.group(3), m.group(4)
    new = old[len(BAK) + 1:]
    lucj = sorted(glob.glob(f'{os.path.dirname(new)}/{shots}_{name}_{basis}_L1_real_ibm_*_LUCJ_counts.npz'))
    for tag, f in [('dLUCJ_old', old), ('dLUCJ_new', new)] + [('LUCJ', f) for f in lucj]:
        if not os.path.exists(f):
            continue
        try:
            o = cd.analyze(f)
        except Exception as e:
            o = dict(error=repr(e)[:120])
        o.update(name=name, basis=basis, shots=shots, version=tag, file=f,
                 backend=re.search(r'_real_(ibm_[a-z]+)_', f).group(1))
        rows.append(o)
        print('done', name, basis, shots, tag, flush=True)

pd.DataFrame(rows).to_csv('counts_diagnostics_recombination.csv', index=False)
print('wrote counts_diagnostics_recombination.csv')
