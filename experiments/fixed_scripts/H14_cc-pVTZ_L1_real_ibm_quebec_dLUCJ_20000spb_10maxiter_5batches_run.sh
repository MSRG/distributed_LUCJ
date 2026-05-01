# Fix: OOM at 320.0 GB — doubling mem-per-cpu to 10GB
#!/bin/bash
#SBATCH --time=5-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="'H14_cc-pVTZ_L1_real_ibm_quebec_dLUCJ_20000spb_10maxiter_5batches'"
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --mem-per-cpu=10GB
#SBATCH --error=H14_cc-pVTZ_L1_real_ibm_quebec_dLUCJ_20000spb_10maxiter_5batches_post_process.e%J
#SBATCH --output=H14_cc-pVTZ_L1_real_ibm_quebec_dLUCJ_20000spb_10maxiter_5batches_post_process.o%J

set -e

echo 'About to run python file'
module load python/3.10
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

echo "TEMP DIR: $SLURM_TMPDIR"
virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install /scratch/gjones/wheels/fulqrum*.whl
pip install -e /home/gjones/scratch/distributed_LUCJ/
pip install openfermion

export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=64
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
python H14_cc-pVTZ_L1_real_ibm_quebec_dLUCJ_20000spb_10maxiter_5batches_post_process.py
echo "File run complete for $NAME."
