#!/bin/bash
#SBATCH --time=1-00:00:00
#SBATCH --account=def-jacobsen
#SBATCH --job-name="RANDOM_1000000_dodecacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches"
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=188G
#SBATCH --error=RANDOM_1000000_dodecacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.e%J
#SBATCH --output=RANDOM_1000000_dodecacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.o%J

set -e

echo 'About to run python file'
module load python/3.11
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

echo "TEMP DIR: $SLURM_TMPDIR"
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# virtualenv --no-download $SLURM_TMPDIR/env
# source $SLURM_TMPDIR/env/bin/activate
# pip install --no-index --upgrade pip
# pip install --find-links=/home/gjones/projects/def-jacobsen/gjones/wheels/ fulqrum
# pip install -e /home/gjones/scratch/distributed_LUCJ/
# pip install openfermion

export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_MAX_THREADS=$SLURM_CPUS_PER_TASK

# new dlucj (935826a4: Fulqrum float energies, residual 1e-5) from a separate checkout; the main
# checkout stays on 047208cc for jobs already queued
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
python -c "import dlucj, os, sys; sys.exit(0 if os.path.realpath(dlucj.__file__).startswith(os.path.realpath(os.path.expanduser('~/scratch/distributed_LUCJ')) + '/') else 'dlucj not from ~/scratch/distributed_LUCJ: ' + dlucj.__file__)"
echo "Running in directory: $(pwd)"
python RANDOM_1000000_dodecacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.py
rm -rf $SLURM_TMPDIR || true
echo "File run complete."
