#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=marginal_H34_STO3G_K10
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=marginal_control_trillium.o%j
# Arno round 4 (M9/S11): LUCJ hardware samples with beta halves permuted across shots, H34 STO-3G pittsburgh 1e6, n_b = 10.
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
export OMP_NUM_THREADS=192 OPENBLAS_NUM_THREADS=192 MKL_NUM_THREADS=192 NUMEXPR_NUM_THREADS=192 NUMEXPR_MAX_THREADS=192
cd $HOME/scratch/distributed_LUCJ/experiments
python marginal_control.py --num-batches 10 --seed 0
