"""Whole-chip job-time medians for the diatomic 10^4 dLUCJ batches on ibm_aachen. They live in the
"IBM Quantum Credits eu-de" instance (not IBM_QUANTUM_INSTANCE_EU); jobid files hold batch ids, matched via session_id."""
import os, glob, re, warnings, logging; warnings.filterwarnings('ignore'); logging.disable(logging.WARNING)
import numpy as np, pandas as pd
from qiskit_ibm_runtime import QiskitRuntimeService as S
os.chdir('/Users/grierjones/distributed_LUCJ/experiments')
tok = os.environ['IBM_QUANTUM_TOKEN_EU']
crn = [i['crn'] for i in S(channel='ibm_quantum_platform', token=tok).instances() if i['name'] == 'IBM Quantum Credits eu-de'][0]
sv = S(channel='ibm_quantum_platform', token=tok, instance=crn)
files = [f for f in glob.glob('*/*/L[13]/10000_*_real_ibm_aachen_dLUCJ_jobid.txt') if not re.match(r'(H\d+|\w*acene)/', f)]
sid = {f: open(f).read().split()[0].strip() for f in files}
print(len(files), 'files,', len(set(sid.values())), 'distinct batch ids', flush=True)
jobs = sv.jobs(backend_name='ibm_aachen', limit=5000, descending=False)
first = {}
for j in jobs:
    if j.session_id not in first or j.creation_date < first[j.session_id]: first[j.session_id] = j.creation_date
print(len(jobs), 'jobs,', len(first), 'batches in instance', flush=True)
bk = sv.backend('ibm_aachen'); cache = {}; rows = []; miss = []
for f in sorted(files):
    w = first.get(sid[f])
    if w is None: miss.append(f); continue
    ck = w.strftime('%Y-%m-%d %H')
    if ck not in cache:
        p = bk.properties(datetime=w.replace(tzinfo=None))
        err2 = np.array([next(x.value for x in g.parameters if x.name == 'gate_error') for g in p.gates if g.gate == 'cz'])
        ro = np.array([p.readout_error(q) for q in range(len(p.qubits))])
        cache[ck] = dict(cal_date=str(p.last_update_date)[:16], cz_median_all=np.median(err2), cz_median_op=np.median(err2[err2 < 1]),
                         n_edges_err1=int((err2 >= 1).sum()), ro_median_all=np.median(ro))
        print(ck, cache[ck], flush=True)
    rows.append(dict(file=os.path.basename(f), backend='ibm_aachen', run_date=str(w)[:16], **cache[ck]))
pd.DataFrame(rows).to_csv('manuscript_data/qpu_chip_calibration_diatomics_aachen.csv', index=False)
print('wrote', len(rows), 'missing', len(miss), miss[:3])
