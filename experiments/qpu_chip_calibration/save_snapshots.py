"""Save the full IBM backend calibration (BackendProperties.to_dict()) in effect for every hardware run of the paper,
for the data deposit (Arno 11-27 point 8). Reads the job-time tables written by chains_polyacenes.py,
diatomics_aachen.py and diatomics_quebec.py, fetches one snapshot per distinct (backend, calibration), and writes
  manuscript_data/qpu_calibration_snapshots/<backend>_<cal_date>.json.gz
  manuscript_data/qpu_calibration_snapshots/index.csv   (run file -> snapshot file)
Read-only IBM queries. Run with the IBM_QUANTUM_TOKEN* variables from ~/.zshrc."""
import os, gzip, json, datetime as dt, warnings, logging; warnings.filterwarnings('ignore'); logging.disable(logging.WARNING)
import pandas as pd
from qiskit_ibm_runtime import QiskitRuntimeService as S

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
OUTDIR = 'manuscript_data/qpu_calibration_snapshots'
os.makedirs(OUTDIR, exist_ok=True)
tabs = ['manuscript_data/qpu_chip_calibration_chains.csv',
        'manuscript_data/qpu_chip_calibration_diatomics_aachen.csv',
        'manuscript_data/qpu_chip_calibration_diatomics_quebec.csv']
runs = pd.concat([pd.read_csv(t).assign(table=os.path.basename(t)) for t in tabs], ignore_index=True)
runs = runs.dropna(subset=['backend', 'run_date', 'cal_date'])
svc = [S(channel='ibm_quantum_platform', token=os.environ['IBM_QUANTUM_TOKEN' + s]) for s in ('_QC', '', '_NA', '_EU')]
bk = {}


def backend(name):
    if name not in bk:
        for s in svc:
            try:
                bk[name] = s.backend(name)
                break
            except Exception:
                continue
    return bk[name]


def default(o):
    return o.isoformat() if isinstance(o, (dt.datetime, dt.date)) else str(o)


index = []
for (name, cal), grp in runs.groupby(['backend', 'cal_date']):
    fn = f"{name}_{cal.replace(' ', 'T').replace(':', '')}.json.gz"
    path = os.path.join(OUTDIR, fn)
    if not os.path.exists(path):
        when = dt.datetime.fromisoformat(grp['run_date'].iloc[0])
        p = backend(name).properties(datetime=when)
        got = str(p.last_update_date)[:16]
        if got != cal:
            print('WARNING', name, cal, 'returned calibration', got, flush=True)
        with gzip.open(path, 'wt') as f:
            json.dump(p.to_dict(), f, default=default)
        print('saved', fn, len(grp), 'runs', flush=True)
    for _, r in grp.iterrows():
        index.append(dict(table=r['table'], file=r['file'], backend=name, run_date=r['run_date'], cal_date=cal, snapshot=fn))
pd.DataFrame(index).sort_values(['table', 'file']).to_csv(os.path.join(OUTDIR, 'index.csv'), index=False)
print('runs', len(index), 'snapshots', runs.groupby(['backend', 'cal_date']).ngroups)
