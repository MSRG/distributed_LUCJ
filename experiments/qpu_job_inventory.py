import os, glob, re, warnings, json; warnings.filterwarnings('ignore')
import logging; logging.disable(logging.WARNING)
from qiskit_ibm_runtime import QiskitRuntimeService as S
svc = {}
for suf in ('', '_NA', '_EU', '_QC'):  # _QC: PINQ2 account, which holds the ibm_quebec jobs
    svc['env'+suf] = S(channel='ibm_quantum_platform', token=os.environ['IBM_QUANTUM_TOKEN'+suf], instance=os.environ['IBM_QUANTUM_INSTANCE'+suf])
names = [f'H{n}' for n in (2,10,18,26,34,42,50)] + ['undecacene','dodecacene','icosacene','henicosacene']
rows = []
# ibm_quebec jobs sit on archived PINQ2 instances that the API may not list; their creation times were read from the
# account's workloads CSV (quantum.cloud.ibm.com/workloads/download/csv?user=me) into manuscript_data/quebec_job_times.csv.
import csv, datetime as dt
qtimes = {r['id']: r for r in csv.DictReader(open('manuscript_data/quebec_job_times.csv'))}
for n in names:
    for f in sorted(glob.glob(f'{n}/*/L1/*_jobid.txt')):
        jid = open(f).read().strip().split()[0] if open(f).read().strip() else ''
        found = None
        for k, s in svc.items():
            try:
                if re.fullmatch(r'[0-9a-f-]{36}', jid):
                    js = s.jobs(session_id=jid, limit=100)
                    if js: found = (k, 'session', len(js), js[0].backend().name, str(js[-1].creation_date)[:16]); break
                else:
                    j = s.job(jid); found = (k, 'job', 1, j.backend().name, str(j.creation_date)[:16]); break
            except Exception as e:
                pass
        if not found and jid in qtimes:
            t = dt.datetime.fromisoformat(qtimes[jid]['created_utc'].replace('Z', '+00:00')).astimezone()
            found = ('env_QC', 'session' if '-' in jid else 'job', None, 'ibm_quebec', str(t)[:16])
        rows.append(dict(file=f, id=jid, acct=found and found[0], kind=found and found[1], njobs=found and found[2], backend=found and found[3], created=found and found[4]))
        print(f, '|', found)
json.dump(rows, open('manuscript_data/qpu_job_inventory.json','w'), indent=1)
