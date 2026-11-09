#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=v2pack_tri_1109_3
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=v2_jobs/trillium/v2pack_tri_1109_3.o%j
# 2 v2 run(s) duplicated onto Trillium 2026-11-09 (no start estimate on Fir/Rorqual/Nibi); the other copies stay queued.
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# $HOME is read-only on Trillium compute nodes
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments
OMP_NUM_THREADS=96 OPENBLAS_NUM_THREADS=96 MKL_NUM_THREADS=96 NUMEXPR_NUM_THREADS=96 NUMEXPR_MAX_THREADS=96 \
  taskset -c 0-95 python v2_jobs/nibi_rrg-jacobsen-ab/v2_80000_H34_cc-pVDZ_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_10batches_post_process.py > v2_jobs/trillium/v2_80000_H34_cc-pVDZ_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_10batches.log 2>&1 &
OMP_NUM_THREADS=96 OPENBLAS_NUM_THREADS=96 MKL_NUM_THREADS=96 NUMEXPR_NUM_THREADS=96 NUMEXPR_MAX_THREADS=96 \
  taskset -c 96-191 python v2_jobs/nibi_rrg-jacobsen-ab/v2_80000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.py > v2_jobs/trillium/v2_80000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches.log 2>&1 &
wait
echo 'All packed jobs finished.'
