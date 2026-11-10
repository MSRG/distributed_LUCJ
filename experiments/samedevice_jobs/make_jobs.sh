#!/bin/bash
# H34 LUCJ 8x10^4 on ibm_pittsburgh (Arno 2026-11-10 item 1, same-device comparison with dLUCJ):
# v2 post-processing jobs, identical settings to the ibm_quebec LUCJ v2 runs (only backend/counts path differ).
# Python files come from v2_jobs/ (quebec v2 templates); run.sh from the current uniform_jobs/ templates
# (main checkout on PYTHONPATH, Fir/Rorqual need srun --mpi=pmix). Writes files only, no sbatch.
set -e
cd "$(dirname "$0")/.."
for b in STO-3G cc-pVDZ cc-pVTZ; do for K in 10 15 20; do
  q=v2_80000_H34_${b}_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_${K}batches
  p=v2_80000_H34_${b}_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_${K}batches
  py=samedevice_jobs/${p}_post_process.py
  sed -e 's/ibm_quebec/ibm_pittsburgh/g' -e "s#^old_energy_file = .*#old_energy_file = ''#" \
      v2_jobs/nibi_rrg-jacobsen-ab/${q}_post_process.py > $py
  for d in nibi_rrg-jacobsen-ab fir_def-jacobsen; do
    u=uniform_jobs/$d/v2_UNIFORM_80000_H34_STO-3G_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_${K}batches_run.sh
    sed -e "s#v2_UNIFORM_80000_H34_STO-3G_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_${K}batches#${p}#g" \
        -e "s#uniform_jobs/nibi_rrg-jacobsen-ab/${p}_post_process.py#${py}#" $u > samedevice_jobs/$d/${p}_run.sh
  done
done; done
grep -L pittsburgh samedevice_jobs/*_post_process.py && echo "ERROR: missing backend swap" || true
grep -c quebec samedevice_jobs/*_post_process.py samedevice_jobs/*/*_run.sh | grep -v ':0$' || echo "no quebec left"
