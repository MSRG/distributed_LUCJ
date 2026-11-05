"""Classical cost of each v2 SQD post-processing run (chains and acenes).

    python v2_run_cost.py      # writes manuscript_data/v2_run_cost.csv

Sources (fetched 2026-11-05):
  v2_jobs/logs/<cluster>/v2_*        job logs (Nibi/Fir: <job>_post_process.o<jobid>; Trillium: <job>.log inside a pack)
  v2_jobs/logs/trillium/packs/*.sh   Trillium pack scripts; `srun ... -c <cores> python <job>_post_process.py` per run
  v2_jobs/sacct_<cluster>.txt        `sacct -P --format=JobID,JobName%150,State,Elapsed,ElapsedRaw,AllocCPUS,CPUTimeRAW,
                                     ReqMem,MaxRSS,End` (Nibi/Trillium from 2026-09-01, Fir from 2026-09-01 in 24-day windows)
Columns:
  sqd_h     SQD wall-clock hours = sum of the "Iter k took" lines of the log (excludes start-up and file I/O)
  cores     cores the run had: sacct AllocCPUS for a Nibi/Fir job, the srun -c value for a Trillium pack member
            (pack members share a node with --overlap, so this is a nominal allocation)
  core_h    sqd_h * cores
  wall_h, maxrss_gb   Slurm elapsed hours and peak memory (Nibi/Fir jobs only)
  source    'log' (sqd_h from a complete log) or 'sacct' (no complete local log: core_h = Slurm elapsed * cores,
            which includes start-up and I/O, so it is a little higher than the log-based value)
"""
import glob
import os
import re

import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
NAME = re.compile(r'v2_(\d+)_(\w+?)_([^_]+)_L(\d)_real_(ibm_\w+?)_(d?LUCJ)_(\d+)spb_(\d+)maxiter_(\d+)batches')
ITER = re.compile(r'^Iter (\d+) took:?\s*([\d.]+)', re.M)


def gb(x):
    if not isinstance(x, str) or not x:
        return float('nan')
    u = {'K': 1 / 1024 ** 2, 'M': 1 / 1024, 'G': 1.0, 'T': 1024.0}
    return float(x[:-1]) * u[x[-1]] if x[-1] in u else float(x) / 1024 ** 3


acc = {}
for f in glob.glob('v2_jobs/sacct_*.txt'):
    a = pd.read_csv(f, sep='|', dtype=str)
    rss = a[a.JobID.str.endswith('.batch')].assign(j=lambda x: x.JobID.str[:-6]).set_index('j').MaxRSS
    for _, r in a[a.JobID.str.fullmatch(r'\d+')].iterrows():
        acc[r.JobID] = dict(cores=int(r.AllocCPUS), wall_h=int(r.ElapsedRaw) / 3600, maxrss_gb=gb(rss.get(r.JobID)),
                            name=r.JobName, state=r.State, end=r.End, cluster=os.path.basename(f)[6:-4])
pack = {}
for f in glob.glob('v2_jobs/logs/trillium/packs/*.sh'):
    for c, job in re.findall(r'srun .*?-c (\d+) python \S*?/(v2_\S+?)_post_process\.py', open(f).read()):
        pack[job] = int(c)

rows = []
for path in glob.glob('v2_jobs/logs/*/v2_*'):
    m = NAME.search(os.path.basename(path))
    if not m:
        continue
    shots, name, basis, layers, backend, method, spb, maxiter, K = m.groups()
    its = ITER.findall(open(path, errors='replace').read())
    if len(its) < int(maxiter):
        continue
    cluster = path.split(os.sep)[2]
    job = m.group(0)
    jid = os.path.basename(path).rsplit('.o', 1)[-1] if '.o' in os.path.basename(path) else None
    info = acc.get(jid, {}) if jid else {}
    cores = info.get('cores') or pack.get(job)
    sqd_h = sum(float(t) for _, t in its) / 3600
    rows.append(dict(name=name, basis=basis, layers=int(layers), method=method, backend=backend, shots=int(shots),
                     spb=int(spb), maxiter=int(maxiter), batches=int(K), cluster=cluster, jobid=jid, sqd_h=sqd_h,
                     cores=cores, core_h=sqd_h * cores if cores else float('nan'), wall_h=info.get('wall_h'),
                     maxrss_gb=info.get('maxrss_gb'), source='log', rank=1, log=path))
# Runs without a complete local log: the latest COMPLETED Slurm job of that name, core_h = elapsed * allocated cores
for jid, a in sorted(acc.items(), key=lambda kv: kv[1]['end']):
    m = NAME.fullmatch(a['name'])
    if not m or a['state'] != 'COMPLETED':
        continue
    shots, name, basis, layers, backend, method, spb, maxiter, K = m.groups()
    rows.append(dict(name=name, basis=basis, layers=int(layers), method=method, backend=backend, shots=int(shots),
                     spb=int(spb), maxiter=int(maxiter), batches=int(K), cluster=a['cluster'], jobid=jid, sqd_h=float('nan'),
                     cores=a['cores'], core_h=a['wall_h'] * a['cores'], wall_h=a['wall_h'], maxrss_gb=a['maxrss_gb'],
                     source='sacct', rank=0, log=None))
df = pd.DataFrame(rows).sort_values('rank')
key = ['name', 'basis', 'layers', 'method', 'backend', 'shots', 'spb', 'maxiter', 'batches']
df = df.drop_duplicates(key, keep='last').drop(columns='rank').sort_values(key)
df.to_csv('manuscript_data/v2_run_cost.csv', index=False)
print('wrote manuscript_data/v2_run_cost.csv', len(df), 'rows;', int(df.cores.isna().sum()), 'without a core count')
