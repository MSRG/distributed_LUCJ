"""Per-run statistics that the v2/v3 energy JSONs do not store, parsed from the Fulqrum SQD job logs.

    python v2_log_stats.py        # reads v2_jobs/logs/*/ and v3_jobs/logs/*/, writes manuscript_data/v2_log_stats.csv

v2 logs (v2_<run>_post_process.o<jobid>) belong to the batch-fixed runs (*_v2_energy_*.json; every reported LUCJ value),
v3 logs (v3_abs_<run>_post_process.o<jobid>) to the dLUCJ reruns from the signed counts (*_dLUCJ_v3_abs_energy_*.json);
the column 'version' says which. Copy new logs from the clusters into v2_jobs/logs/<cluster>/ or v3_jobs/logs/<cluster>/.

For each completed chain/acene v2 run (final iteration only):
  E_min        lowest batch energy = the reported final_energy of the JSON (checked below)
  E_mean/E_std mean and standard deviation over the K batch energies
  dim_eff      determinants RAMPS kept for the lowest-energy batch, i.e. the dimension actually diagonalized;
               the JSON's final_subspace_dimension is the nominal (samples per batch)^2 alpha x beta grid
  dim_eff_max  largest RAMPS selection over the K batches
  iters        iterations completed
  dE_last      energy drop of the best batch over the last iteration (convergence check)
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
NAME = re.compile(r'^(v2|v3_abs)_(\d+)_(\w+?)_([^_]+)_L(\d)_real_(ibm_\w+?)_(d?LUCJ)_(\d+)spb_(\d+)maxiter_(\d+)batches')


def parse(path):
    iters, cur = [], None
    for line in open(path, errors='replace'):
        if line.startswith('ITERATION'):
            cur = {'n': [], 'E': [], 'best': None}
            iters.append(cur)
        elif cur is None:
            continue
        elif 'RAMPS num selected bitstrings:' in line:
            cur['n'].append(int(line.split()[-1]))
        elif line.strip().startswith('Total Energy:'):
            cur['E'].append(float(line.split()[-1]))
        elif 'Best of' in line and 'batches this iteration' in line:
            cur['best'] = float(line.split()[-1])
    done = [it for it in iters if it['best'] is not None]
    return done


rows = []
for path in sorted(glob.glob('v2_jobs/logs/*/v2_*') + glob.glob('v3_jobs/logs/*/v3_abs_*')):
    m = NAME.search(os.path.basename(path))
    if not m:
        continue
    tag, shots, name, basis, layers, backend, method, spb, maxiter, K = m.groups()
    its = parse(path)
    if len(its) < int(maxiter):
        continue
    last = its[-1]
    E, n = np.array(last['E']), np.array(last['n'])
    if len(E) != int(K) or len(n) != int(K):
        continue
    i = int(E.argmin())
    rows.append(dict(name=name, basis=basis, method=method, backend=backend, shots=int(shots), version=tag[:2], spb=int(spb),
                     maxiter=int(maxiter), batches=int(K), iters=len(its), E_min=E.min(), E_mean=E.mean(), E_std=E.std(ddof=1),
                     dim_eff=int(n[i]), dim_eff_max=int(n.max()), dE_last=its[-2]['best'] - last['best'],
                     log=os.path.relpath(path)))

df = pd.DataFrame(rows)

# The lowest final-iteration batch energy must be the JSON's final_energy; drop logs that belong to a different run.
# Done before de-duplicating: the same run was post-processed on several clusters (unseeded, so with different
# energies; see duplicate_runs/), and only the log of the copy whose JSON was kept may be used.
ok = []
for _, r in df.iterrows():
    f = (f"{r['name']}/{r['basis']}/L1/{r['shots']}_{r['name']}_{r['basis']}_L1_real_{r['backend']}_{r['method']}"
         f"_{'v2' if r['version'] == 'v2' else 'v3_abs'}_energy_{r['spb']}spb_{r['maxiter']}maxiter_{r['batches']}batches.json")
    ok.append(os.path.exists(f) and abs(json.load(open(f))['final_energy'] - r['E_min']) < 1e-6)
df = df[ok].drop_duplicates(['name', 'basis', 'method', 'backend', 'shots', 'version', 'spb', 'maxiter', 'batches'], keep='last')
df.to_csv('manuscript_data/v2_log_stats.csv', index=False)
print('wrote manuscript_data/v2_log_stats.csv', len(df), 'rows')
