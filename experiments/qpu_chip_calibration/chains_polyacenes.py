"""Whole-chip median 2Q (CZ) error over all edges and median readout error over all qubits, from the backend
calibration in effect at each job's creation time (backend.properties(datetime=...)). Read-only IBM queries."""
import os, json, re, datetime as dt, warnings, logging; warnings.filterwarnings('ignore'); logging.disable(logging.WARNING)
import numpy as np, pandas as pd
from qiskit_ibm_runtime import QiskitRuntimeService as S
os.chdir('/Users/grierjones/distributed_LUCJ/experiments')
OUT = 'manuscript_data/qpu_chip_calibration_chains.csv'
svc = {'env'+s: S(channel='ibm_quantum_platform', token=os.environ['IBM_QUANTUM_TOKEN'+s], instance=os.environ['IBM_QUANTUM_INSTANCE'+s]) for s in ('', '_NA', '_EU', '_QC')}
inv = [r for r in json.load(open('manuscript_data/qpu_job_inventory.json')) if r['acct']]
# keep the runs used in the paper: 8e4 / 1e6 prefixed, no ibm_quebec dLUCJ
inv = [r for r in inv if re.match(r'.*/(80000|1000000)_', r['file']) and not ('ibm_quebec' in r['file'] and '_dLUCJ' in r['file'])]
bk, cache, rows = {}, {}, []
for r in inv:
    when = dt.datetime.fromisoformat(r['created'])
    key = (r['acct'], r['backend'])
    if key not in bk: bk[key] = svc[r['acct']].backend(r['backend'])
    ck = (r['backend'], when.strftime('%Y-%m-%d %H'))
    if ck not in cache:
        p = bk[key].properties(datetime=when)
        e2 = [(g.qubits, g.parameters) for g in p.gates if g.gate == 'cz']
        err2 = np.array([next(x.value for x in pars if x.name == 'gate_error') for _, pars in e2])
        op2 = np.array([p.is_gate_operational('cz', q) for q, _ in e2])
        nq = len(p.qubits)
        ro = np.array([p.readout_error(q) for q in range(nq)])
        opq = np.array([p.is_qubit_operational(q) for q in range(nq)])
        cache[ck] = dict(cal_date=str(p.last_update_date)[:16], n_edges=len(err2), n_edges_nonop=int((~op2).sum()),
                         n_edges_err1=int((err2 >= 1).sum()),
                         cz_median_all=np.median(err2), cz_median_op=np.median(err2[op2 & (err2 < 1)]),
                         n_qubits=nq, n_qubits_nonop=int((~opq).sum()),
                         ro_median_all=np.median(ro), ro_median_op=np.median(ro[opq]))
        print(ck, {k: (round(v, 6) if isinstance(v, float) else v) for k, v in cache[ck].items()}, flush=True)
    rows.append(dict(file=os.path.basename(r['file']).replace('_jobid.txt', ''), backend=r['backend'], run_date=r['created'], **cache[ck]))
pd.DataFrame(rows).to_csv(OUT, index=False)
print('wrote', len(rows), 'rows,', len(cache), 'distinct calibrations')
