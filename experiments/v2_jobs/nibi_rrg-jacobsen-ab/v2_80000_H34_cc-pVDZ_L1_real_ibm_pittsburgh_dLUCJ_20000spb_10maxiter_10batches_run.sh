#!/bin/bash
#SBATCH --time=1-16:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="v2_80000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches"
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=284G
#SBATCH --error=v2_80000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.e%J
#SBATCH --output=v2_80000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.o%J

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
export OMP_NUM_THREADS=48
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_MAX_THREADS=$SLURM_CPUS_PER_TASK

# dlucj from this checkout (no per-job pip install: it would rewrite the shared env under running jobs)
export PYTHONPATH=/scratch/gjones/distributed_LUCJ_v2:$PYTHONPATH
python -c "import dlucj, sys; sys.exit(0 if dlucj.__file__.startswith('/scratch/gjones/distributed_LUCJ_v2/') else 'dlucj not from distributed_LUCJ_v2: ' + dlucj.__file__)"
cd $HOME/scratch/distributed_LUCJ/experiments

echo "Running in directory: $(pwd)"
python v2_jobs/nibi_rrg-jacobsen-ab/v2_80000_H34_cc-pVDZ_L1_real_ibm_pittsburgh_dLUCJ_20000spb_10maxiter_10batches_post_process.py
rm -rf $SLURM_TMPDIR
echo "File run complete."
