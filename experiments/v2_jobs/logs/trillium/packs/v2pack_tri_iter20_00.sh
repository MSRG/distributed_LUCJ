#!/bin/bash -l
#SBATCH --account=def-jacobsen
#SBATCH --job-name=v2pack_tri_iter20_00
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=v2_jobs/trillium/v2pack_tri_iter20_00.o%j
# 3 v2 jobs duplicated from Fir's pending queue (H42 1M LUCJ K=10, max_iterations=20), packed on one whole node (552 GB requested on Fir in total).
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# $HOME is read-only on Trillium compute nodes
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments
OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 NUMEXPR_NUM_THREADS=64 NUMEXPR_MAX_THREADS=64 \
  srun --overlap --cpu-bind=none -n 1 -c 64 python v2_jobs/fir_def-jacobsen/v2_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_20maxiter_10batches_post_process.py > v2_jobs/trillium/v2_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_20maxiter_10batches.log 2>&1 &
OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 NUMEXPR_NUM_THREADS=64 NUMEXPR_MAX_THREADS=64 \
  srun --overlap --cpu-bind=none -n 1 -c 64 python v2_jobs/fir_def-jacobsen/v2_1000000_H42_cc-pVDZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_20maxiter_10batches_post_process.py > v2_jobs/trillium/v2_1000000_H42_cc-pVDZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_20maxiter_10batches.log 2>&1 &
OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 NUMEXPR_NUM_THREADS=64 NUMEXPR_MAX_THREADS=64 \
  srun --overlap --cpu-bind=none -n 1 -c 64 python v2_jobs/fir_def-jacobsen/v2_1000000_H42_cc-pVTZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_20maxiter_10batches_post_process.py > v2_jobs/trillium/v2_1000000_H42_cc-pVTZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_20maxiter_10batches.log 2>&1 &
wait
echo 'All packed jobs finished.'
