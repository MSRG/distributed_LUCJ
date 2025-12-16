#!/bin/bash
#SBATCH --time=1-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --job-name="('dLUCJ/cc-pVDZ/H34',)"
#SBATCH --ntasks-per-node=80
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=15000M
#SBATCH --error=H34_cc-pVDZ_L1_real_ibm_quebec_dLUCJ_post_process.e%J
#SBATCH --output=H34_cc-pVDZ_L1_real_ibm_quebec_dLUCJ_post_process.o%J

if [ -z "$NAME" ]; then
    NAME="unnamed_job"
fi

echo "Job name: $NAME"

echo 'About to run python file'
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
module load openblas
source /lustre09/project/6004825/gjones/ENV/bin/activate
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python H34_cc-pVDZ_L1_real_ibm_quebec_dLUCJ_post_process.py

echo "File run complete for $NAME."
