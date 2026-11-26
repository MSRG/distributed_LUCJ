"""Whole-chip job-time medians (as chains_polyacenes.py) for the diatomic 10^4 LUCJ runs on ibm_quebec.
These jobs are visible to the PINQ2 key (_QC) only when no instance is pinned."""
import os, glob, re, datetime as dt, warnings, logging; warnings.filterwarnings('ignore'); logging.disable(logging.WARNING)
import numpy as np, pandas as pd
from qiskit_ibm_runtime import QiskitRuntimeService as S
os.chdir('/Users/grierjones/distributed_LUCJ/experiments')
OUT = 'manuscript_data/qpu_chip_calibration_diatomics_quebec.csv'
svc = {'env'+s: S(channel='ibm_quantum_platform', token=os.environ['IBM_QUANTUM_TOKEN'+s]) for s in ('', '_NA', '_EU', '_QC')}
files = [f for f in glob.glob('*/*/L[13]/*_jobid.txt') if not re.match(r'(H\d+|\w*acene)/', f)
         and (re.search(r'/[A-Za-z]+_[^/]*_real_ibm_quebec_LUCJ_jobid', f))]
print(len(files), 'diatomic job files', flush=True)
order = ['env_QC', 'env', 'env_NA', 'env_EU']
bk, cache, rows, miss = {}, {}, [], []
for i, f in enumerate(sorted(files)):
    jid = open(f).read().split()[0].strip()
    job = acct = None
    for a in order:
        try: job = svc[a].job(jid); acct = a; break
        except Exception:
            try:
                js = svc[a].jobs(session_id=jid, limit=1)
                if js: job = js[0]; acct = a; break
            except Exception: pass
    if job is None: miss.append(f); continue
    order.remove(acct); order.insert(0, acct)
    when = job.creation_date.replace(tzinfo=None) if job.creation_date.tzinfo is None else job.creation_date
    be = job.backend().name
    key = (acct, be)
    if key not in bk: bk[key] = svc[acct].backend(be)
    ck = (be, when.strftime('%Y-%m-%d %H'))
    if ck not in cache:
        p = bk[key].properties(datetime=when)
        e2 = [(g.qubits, g.parameters) for g in p.gates if g.gate == 'cz']
        err2 = np.array([next(x.value for x in pars if x.name == 'gate_error') for _, pars in e2])
        nq = len(p.qubits); ro = np.array([p.readout_error(q) for q in range(nq)])
        cache[ck] = dict(cal_date=str(p.last_update_date)[:16], cz_median_all=np.median(err2), cz_median_op=np.median(err2[err2 < 1]),
                         n_edges_err1=int((err2 >= 1).sum()), ro_median_all=np.median(ro))
        print(i, ck, cache[ck], flush=True)
    rows.append(dict(file=os.path.basename(f), backend=be, run_date=str(when)[:16], **cache[ck]))
pd.DataFrame(rows).to_csv(OUT, index=False)
print('wrote', len(rows), 'missing', len(miss), miss[:5])
