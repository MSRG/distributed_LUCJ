#!/usr/bin/env python
"""Dice solver on the signed dLUCJ diatomic counts (v3), packed into a few Nibi jobs.

The 12-01 v3 diatomic reruns (v3_local_diatomics.py) ran PySCF for all 280 dLUCJ combinations and Fulqrum for the 72
closed shells on the laptop. Dice needs MPI, so it was never rerun on the signed counts, and the SI solver comparison
(diatomic_solvers.py, si_diatomic_solvers.png) still used the pre-fix dLUCJ Dice energies. This writes, for every
(molecule, basis, L) with *_aachen_dLUCJ_signed_counts.npz, the per-combination job of diatomic_solvers_rerun.py
(input_template; SOLVERS=dice, Dice ignores the weights) and packs them into N_JOBS Slurm scripts for Nibi that run
their combinations one after another with N_RANKS Dice ranks. Output: *_dLUCJ_v3_energy_..._dice.txt (+ SCI state).

    python diatomic_dice_v3_nibi.py [n_jobs]     # writes v3_jobs/nibi_dice_diatomics/; never submits

Submit only with explicit approval (nibi-job-submission-approval).
"""
import glob
import os
import sys

import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
sys.path.insert(0, BASE)
from diatomic_solvers_rerun import input_template  # noqa: E402

N_JOBS = int(sys.argv[1]) if len(sys.argv) > 1 else 10
N_RANKS = 8
OUT = os.path.join('v3_jobs', 'nibi_dice_diatomics')

SBATCH = """#!/bin/bash
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name=dice_v3_{k:02d}
#SBATCH --time={hours}:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={ranks}
#SBATCH --mem-per-cpu=4G
#SBATCH --output={out}/dice_v3_{k:02d}.o%j
#SBATCH --error={out}/dice_v3_{k:02d}.e%j

module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source /home/gjones/scratch/tmp_env/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SOLVERS=dice
# mpirun from inside the python process fails in Nibi jobs (test 29846833, 2026-12-08), as on Fir: launch Dice
# as an srun step (dlucj/dice_launcher.py), single-node shared memory only, retried on a failed call
export DLUCJ_DICE_LAUNCHER="srun --mpi=pmix --overlap" DLUCJ_DICE_ATTEMPTS=3 UCX_TLS=self,sm
export OMPI_MCA_btl_vader_backing_directory=/dev/shm
cd /home/gjones/scratch/distributed_LUCJ/experiments
export PYTHONPATH=/home/gjones/scratch/distributed_LUCJ:$PYTHONPATH
for f in {files}; do
    echo "== $f"
    python $f || echo "FAILED $f"
done
echo done
"""


def main():
    params = pd.read_excel('updated_diatomics_parameters.xlsx', index_col=0)
    os.makedirs(OUT, exist_ok=True)
    pyfiles = []
    for _, row in params.iterrows():
        name, basis = row['name'], row['basis']
        for layers in (1, 3):
            stem = f'{name}/{basis}/L{layers}/10000_{name}_{basis}_L{layers}_real_ibm_aachen_dLUCJ'
            if not os.path.exists(stem + '_signed_counts.npz'):
                continue
            if os.path.exists(stem + '_v3_energy_10000spb_10maxiter_15batches_dice.txt'):
                continue
            py = os.path.join(OUT, f'v3dice_{name}_{basis}_L{layers}.py')
            with open(py, 'w') as f:
                f.write(input_template.format(
                    structure=row['structure'], basis=basis, active_space=row['active_space'], sym=row['sym'],
                    spin_sq=row['spin_sq'], charge=row['charge'], n_froz=row['n_froz'], distributed=True,
                    layers=layers, name=name, n_dice_jobs=N_RANKS, negative_weights='abs', sqd_seed=12345))
            pyfiles.append(py)
    # round-robin so every job gets a mix of basis sets (cc-pVQZ is the slowest)
    for k in range(N_JOBS):
        chunk = pyfiles[k::N_JOBS]
        if not chunk:
            continue
        with open(os.path.join(OUT, f'dice_v3_{k:02d}.sh'), 'w') as f:
            f.write(SBATCH.format(k=k, hours=24, ranks=N_RANKS, out=OUT, files=' '.join(chunk)))
    print(f'{len(pyfiles)} combinations in {min(N_JOBS, len(pyfiles))} jobs under {OUT}/')


if __name__ == '__main__':
    main()
