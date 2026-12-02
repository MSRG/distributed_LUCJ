"""Retrieve an ibm_pittsburgh LUCJ job by the id in <stem>_jobid.txt, save <stem>_counts.npz exactly as
LUCJ.RunDevice does (bit_array_to_arrays on result()[0].data.meas), and move the run files into <name>/<basis>/L1/.
Used for the H34 8x10^4 same-device run (Arno 2026-11-10, item 1), whose submitting process was stopped while queued.

    python fetch_h34_lucj_pittsburgh_80k.py STO-3G [cc-pVDZ ...]
"""
import glob
import os
import shutil
import sys

import numpy as np
from qiskit_ibm_runtime import QiskitRuntimeService
from qiskit_addon_sqd.counts import bit_array_to_arrays

svc = QiskitRuntimeService(channel='ibm_quantum_platform', token=os.environ['IBM_QUANTUM_TOKEN_NA'],
                           instance=os.environ['IBM_QUANTUM_INSTANCE_NA'])
for basis in sys.argv[1:]:
    stem = f'80000_H34_{basis}_L1_real_ibm_pittsburgh_LUCJ'
    out = f'H34/{basis}/L1'
    jid = open(glob.glob(f'{stem}_jobid.txt')[0] if glob.glob(f'{stem}_jobid.txt') else f'{out}/{stem}_jobid.txt').read().strip()
    job = svc.job(jid)
    print(basis, jid, job.status())
    if str(job.status()) not in ('DONE', 'JobStatus.DONE'):
        continue
    bm, p = bit_array_to_arrays(job.result()[0].data.meas)
    np.savez(f'{stem}_counts.npz', bitstring_matrix_full=bm, probs_arr_full=p)
    for f in glob.glob(f'{stem}*'):
        shutil.move(f, os.path.join(out, os.path.basename(f)))
    print('saved', f'{out}/{stem}_counts.npz', bm.shape)
