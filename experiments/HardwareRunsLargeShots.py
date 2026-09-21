"""Submit larger-shot hardware runs for the systems where HCIAnalysis.ipynb says more shots could help.

    python HardwareRunsLargeShots.py            # dry run: list what would be submitted
    python HardwareRunsLargeShots.py --submit   # submit to IBM hardware (uses quantum time)

Needs IBM_QUANTUM_TOKEN in the environment. Counts land in <name>/<basis>/L1/ as
<shots>_<name>_<basis>_L1_real_<backend>_<method>_counts.npz, so existing 80,000-shot files are untouched.
LUCJ is only run where an 80,000-shot LUCJ counts file already exists. Note that for dLUCJ the shots per subcircuit are scaled up internally by the cutting sampling overhead.
"""
import glob
import os
import sys
from itertools import product
from shutil import move

import pandas as pd

from dlucj.generallucj import LUCJ

SUBMIT = '--submit' in sys.argv

# HCIAnalysis section 3: H34 needs ~1e5 to 1e7 shots (10 to 100x the current 80k); H42 needs ~1e7 to 1e10.
SHOTS = [800_000, 8_000_000]
SYSTEMS = ['H34']            # add 'H42' only if the optimistic end (~1e7) is worth the hardware time
METHODS = ['dLUCJ', 'LUCJ']  # dLUCJ on ibm_pittsburgh; LUCJ on ibm_quebec, only where 80k-shot LUCJ counts already exist
BACKEND = {'dLUCJ': 'ibm_pittsburgh', 'LUCJ': 'ibm_quebec'}
INSTANCE = os.environ["IBM_QUANTUM_INSTANCE"]

cols = ['structure', 'basis', 'sym', 'spin_sq', 'charge', 'n_froz', 'active_space']
params = pd.read_excel("h2n_parameters.xlsx", index_col=0)[cols]
params = params[params['basis'] != 'cc-pVQZ']
params = params[[os.path.basename(s).replace(".xyz", "") in SYSTEMS for s in params['structure']]]

n_submit = 0
for n_shots, (_, row) in product(SHOTS, params.iterrows()):
    structure, basis = str(row['structure']), str(row['basis'])
    name = os.path.basename(structure).replace(".xyz", "")
    layers = 1
    for method in METHODS:
        distributed = method == 'dLUCJ'
        backend_name = BACKEND[method]
        out_dir = os.path.join(name, basis, f"L{layers}")
        os.makedirs(out_dir, exist_ok=True)
        stem = f"{n_shots}_{name}_{basis}_L{layers}_real_{backend_name}_{method}"

        if not distributed and not os.path.exists(os.path.join(out_dir, f"80000_{name}_{basis}_L{layers}_real_{backend_name}_LUCJ_counts.npz")):
            print(f"SKIP (no existing 80k LUCJ run): {name} {basis}")
            continue

        if glob.glob(os.path.join(out_dir, f"{stem}_counts.npz")) or glob.glob(f"{stem}_counts.npz"):
            print(f"SKIP (counts exist): {stem}")
            continue
        if not SUBMIT:
            print(f"WOULD SUBMIT: {stem}")
            n_submit += 1
            continue

        print(f"SUBMITTING: {stem}")
        general_name = LUCJ(
            structure, basis, str(row['sym']),
            n_froz=int(row['n_froz']), active_space=eval(row['active_space']),
            n_electrons=None, n_orbitals=None,
            spin_sq=int(row['spin_sq']), charge=int(row['charge']),
            pattern='alltoall' if distributed else 'heavyhex', layers=layers,
            device='real', shots=n_shots, optimization_level=3,
            token=os.environ["IBM_QUANTUM_TOKEN"], channel='ibm_quantum_platform', instance=INSTANCE,
            distributed=distributed, backend_name=backend_name,
            samples_per_batch=20000, max_iterations=10, num_batches=10,
            save_molden=False, verbose=True,
        )(runjobs=True, postprocess=False)
        for f in glob.glob(f"*{general_name}*"):
            try:
                move(f, out_dir)
            except Exception:
                print(f"{f} is in the directory already")
        n_submit += 1

print(f"\n{'submitted' if SUBMIT else 'would submit'}: {n_submit} job set(s)")
