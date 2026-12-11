#!/bin/bash
#SBATCH --time=1-23:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="v3_abs_1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_20batches"
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=691G
#SBATCH --error=v3_abs_1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_20batches_post_process.e%J
#SBATCH --output=v3_abs_1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_20batches_post_process.o%J

set -e

echo 'About to run python file'
module load python/3.11
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

echo "TEMP DIR: $SLURM_TMPDIR"
source /home/gjones/scratch/tmp_env/bin/activate

export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_MAX_THREADS=$SLURM_CPUS_PER_TASK

# dlucj from this checkout (no per-job pip install: it would rewrite the shared env under running jobs)
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments

echo "Running in directory: $(pwd)"
python v3_jobs/nibi_rrg-jacobsen-ab_firdup/v3_abs_1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_20batches_post_process.py
rm -rf $SLURM_TMPDIR || true   # denied on Fir; would mark the job FAILED
echo "File run complete."
