"""Per-run QPU calibration at execution time on the physical qubits/edges actually used (from local ISA .qpy)."""
import os, json, glob, warnings, datetime as dt; warnings.filterwarnings('ignore')
import logging; logging.disable(logging.WARNING)
import numpy as np, pandas as pd
from qiskit import qpy
from qiskit_ibm_runtime import QiskitRuntimeService as S
os.chdir('/Users/grierjones/distributed_LUCJ/experiments')
svc = {'env'+s: S(channel='ibm_quantum_platform', token=os.environ['IBM_QUANTUM_TOKEN'+s], instance=os.environ['IBM_QUANTUM_INSTANCE'+s]) for s in ('', '_NA', '_EU', '_QC')}
inv = json.load(open('manuscript_data/qpu_job_inventory.json'))
bk = {}
rows = []
for r in inv:
    if not r['acct']: continue
    stem = r['file'][:-len('_jobid.txt')]
    qf = sorted(glob.glob(stem + '*.qpy'))
    if not qf: print('no qpy', stem); continue
    used_q, used_e, ncz = set(), set(), 0
    try:
        circs = [c for f in qf for c in qpy.load(open(f, 'rb'))]
    except Exception as e:                       # e.g. QPY written by a newer Qiskit than this environment reads
        print('qpy unreadable', stem, str(e)[:80]); continue
    for c in circs:
        if True:
            for ins in c.data:
                q = tuple(c.find_bit(b).index for b in ins.qubits)
                if ins.operation.name in ('cz', 'ecr', 'cx'):
                    used_e.add(tuple(sorted(q))); used_q.update(q)
                elif ins.operation.name == 'measure':
                    used_q.update(q)
    key = (r['acct'], r['backend'])
    if key not in bk: bk[key] = svc[r['acct']].backend(r['backend'])
    when = dt.datetime.fromisoformat(r['created'])
    try:
        p = bk[key].properties(datetime=when)
    except Exception as e:
        print('props fail', stem, e); continue
    def g(gate, qs):
        try: return p.gate_error(gate, list(qs))
        except Exception:
            try: return p.gate_error(gate, list(qs)[::-1])
            except Exception: return np.nan
    tq = 'cz' if any(gg.gate == 'cz' for gg in p.gates) else 'ecr'
    e2 = np.array([g(tq, e) for e in used_e], float)
    def qp(f, q):
        try: return f(q)
        except Exception: return np.nan
    ro = np.array([qp(p.readout_error, q) for q in used_q]); t1 = np.array([qp(p.t1, q) for q in used_q]) * 1e6; t2 = np.array([qp(p.t2, q) for q in used_q]) * 1e6
    sq = np.array([g('sx', [q]) for q in used_q], float)
    rows.append(dict(file=os.path.basename(stem), backend=r['backend'], run_date=r['created'], cal_date=str(p.last_update_date)[:16],
                     n_qubits_used=len(used_q), n_edges_used=len(used_e),
                     e2q_median=np.nanmedian(e2), e2q_mean=np.nanmean(e2), e2q_max=np.nanmax(e2),
                     e1q_median=np.nanmedian(sq), readout_median=np.nanmedian(ro), readout_mean=np.nanmean(ro),
                     t1_median_us=np.nanmedian(t1), t2_median_us=np.nanmedian(t2)))
    print(rows[-1]['file'], r['backend'], r['created'], 'e2q %.2e ro %.2e' % (rows[-1]['e2q_median'], rows[-1]['readout_median']))
pd.DataFrame(rows).to_csv('manuscript_data/qpu_calibration.csv', index=False)
print('wrote', len(rows))
