#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=uniform_tri_0
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=uniform_jobs/trillium/uniform_tri_0.o%j
# Uniform random-bitstring control (Arno 2026-11-10 item 2); duplicates of the Nibi/Rorqual/Fir/Narval copies.
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# $HOME is read-only on Trillium compute nodes
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments
OMP_NUM_THREADS=192 OPENBLAS_NUM_THREADS=192 MKL_NUM_THREADS=192 NUMEXPR_NUM_THREADS=192 NUMEXPR_MAX_THREADS=192 \
  taskset -c 0-191 python uniform_jobs/nibi_rrg-jacobsen-ab/v2_UNIFORM_80000_H34_STO-3G_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_20batches_post_process.py > uniform_jobs/trillium/v2_UNIFORM_80000_H34_STO-3G_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_20batches.log 2>&1 &
wait
echo 'All packed jobs finished.'
