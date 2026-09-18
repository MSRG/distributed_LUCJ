#!/bin/bash
# H26 LUCJ post-processing: 9 jobs OOM'd in wave 1 (20190601-03, 07-09, 13-15)
# at 1.76 TB = 120 cores x 15 GB. The dLUCJ twins of these jobs completed on
# 64 cores using only 147-404 GB, so the blowup was thread-count driven.
# Resubmit at 64 cores to match the configuration that worked.

for basis in STO-3G cc-pVDZ cc-pVTZ; do
  for nb in 10 15 20; do
    name="80000_H26_${basis}_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_${nb}batches"
    sed -e 's/^#SBATCH --cpus-per-task=.*/#SBATCH --cpus-per-task=64/' \
        -e 's/^export OMP_NUM_THREADS=.*/export OMP_NUM_THREADS=64/' \
        "template_post_process.sh" > "fixed_scripts/${name}_run.sh"
    sbatch "fixed_scripts/${name}_run.sh"
  done
done
