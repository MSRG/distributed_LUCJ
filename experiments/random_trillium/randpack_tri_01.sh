#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=randpack_tri_01
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=random_trillium/randpack_tri_01.o%j
# 2 random-control jobs, duplicated from the Nibi/Narval/Rorqual queues (those copies stay queued).
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# $HOME is read-only on Trillium compute nodes
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments
OMP_NUM_THREADS=96 OPENBLAS_NUM_THREADS=96 MKL_NUM_THREADS=96 NUMEXPR_NUM_THREADS=96 NUMEXPR_MAX_THREADS=96 \
  taskset -c 0-95 python random_trillium/RANDOM_1000000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_25batches_post_process.py > random_trillium/RANDOM_1000000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_25batches.log 2>&1 &
OMP_NUM_THREADS=96 OPENBLAS_NUM_THREADS=96 MKL_NUM_THREADS=96 NUMEXPR_NUM_THREADS=96 NUMEXPR_MAX_THREADS=96 \
  taskset -c 96-191 python random_trillium/RANDOM_1000000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_30batches_post_process.py > random_trillium/RANDOM_1000000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_LUCJ_20000spb_10maxiter_30batches.log 2>&1 &
wait
echo 'All packed jobs finished.'
