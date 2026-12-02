#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=uniform_tri_2
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=uniform_jobs/trillium/uniform_tri_2.o%j
# Uniform random-bitstring control (Arno 2026-11-10 item 2); duplicates of the Nibi/Rorqual/Fir/Narval copies.
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# $HOME is read-only on Trillium compute nodes
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments
OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 NUMEXPR_NUM_THREADS=64 NUMEXPR_MAX_THREADS=64 \
  taskset -c 0-63 python uniform_jobs/fir_def-jacobsen/v2_UNIFORM_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_10batches_post_process.py > uniform_jobs/trillium/v2_UNIFORM_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_10batches.log 2>&1 &
OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 NUMEXPR_NUM_THREADS=64 NUMEXPR_MAX_THREADS=64 \
  taskset -c 64-127 python uniform_jobs/fir_def-jacobsen/v2_UNIFORM_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_15batches_post_process.py > uniform_jobs/trillium/v2_UNIFORM_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_15batches.log 2>&1 &
OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 NUMEXPR_NUM_THREADS=64 NUMEXPR_MAX_THREADS=64 \
  taskset -c 128-191 python uniform_jobs/fir_def-jacobsen/v2_UNIFORM_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_20batches_post_process.py > uniform_jobs/trillium/v2_UNIFORM_1000000_H42_STO-3G_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_20batches.log 2>&1 &
wait
echo 'All packed jobs finished.'
