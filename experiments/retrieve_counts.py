"""Fetch a finished IBM Runtime sampler job and save its counts the way LUCJ.run does.

Usage (from experiments/):
    python retrieve_counts.py <molecule>/<basis>/L<layers>/<stem>_jobid.txt

Writes <stem>_counts.npz next to the jobid file. Needs IBM_QUANTUM_INSTANCE (and a saved account or IBM_QUANTUM_TOKEN).
"""
import os
import sys

import numpy as np
from qiskit_addon_sqd.counts import bit_array_to_arrays
from qiskit_ibm_runtime import QiskitRuntimeService

jobid_path = sys.argv[1]
out = jobid_path.replace("_jobid.txt", "_counts.npz")
if os.path.exists(out):
    sys.exit(f"{out} already exists")

with open(jobid_path) as f:
    job_id = f.read().strip()

service = QiskitRuntimeService(token=os.environ.get("IBM_QUANTUM_TOKEN"),
                               channel="ibm_quantum_platform",
                               instance=os.environ.get("IBM_QUANTUM_INSTANCE"))
job = service.job(job_id)
print(job_id, job.backend().name, job.status())

bitstring_matrix_full, probs_arr_full = bit_array_to_arrays(job.result()[0].data.meas)
np.savez(out, bitstring_matrix_full=bitstring_matrix_full, probs_arr_full=probs_arr_full)
print(f"saved {out}: {bitstring_matrix_full.shape}")
