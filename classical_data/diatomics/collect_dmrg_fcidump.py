"""Collect the dmrg_fcidump_rerun.py results and, with --write, put them into energies.xlsx.

    python collect_dmrg_fcidump.py            # dry run: report every case, change nothing
    python collect_dmrg_fcidump.py --write    # replace the DMRG rows of the rerun cases in energies.xlsx

A case is accepted only if its DMRG energy equals the exact spin-adapted FCI of the same FCIDUMP to within TOL.
Accepted cases are written; anything missing or rejected is listed and left unchanged.
"""
import os
import sys

import openpyxl
import pandas as pd

TOL = 1e-6          # Eh
HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)

todo = pd.read_csv('dmrg_rerun_list.csv')
rows, missing = [], []
for b, m in zip(todo.basis, todo.molecule):
    f = f'{b}/{m}/dmrg_fcidump_Energy.csv'
    if os.path.exists(f):
        rows.append(pd.read_csv(f).iloc[0])
    else:
        missing.append(f'{b}/{m}')
res = pd.DataFrame(rows)
if res.empty:
    sys.exit(f'no results yet; {len(missing)} cases missing')
res['dmrg_minus_fci_mEh'] = (res.DMRG_fcidump - res.FCI) * 1e3
res['old_minus_fci_mEh'] = (res.DMRG_old - res.FCI) * 1e3
res['ok'] = (res.DMRG_fcidump - res.FCI).abs() < TOL
print(res[['basis', 'name', 'ms2', 'old_minus_fci_mEh', 'dmrg_minus_fci_mEh', 'ok']].round(6).to_string(index=False))
print(f'\n{int(res.ok.sum())} accepted, {int((~res.ok).sum())} rejected, {len(missing)} missing')
if missing:
    print('missing:', ', '.join(missing))

if '--write' in sys.argv:
    new = {(r['name'], r.basis): float(r.DMRG_fcidump) for _, r in res[res.ok].iterrows()}
    wb = openpyxl.load_workbook('energies.xlsx')
    ws = wb.active
    hdr = [c.value for c in ws[1]]
    iM, iE, iN, iB = (hdr.index(k) for k in ('Method', 'Energy', 'Name', 'Basis Set'))
    n = 0
    for row in ws.iter_rows(min_row=2):
        key = (row[iN].value, row[iB].value)
        if row[iM].value == 'DMRG' and key in new:
            row[iE].value = new[key]
            n += 1
    wb.save('energies.xlsx')
    print(f'wrote {n} DMRG energies to energies.xlsx')
