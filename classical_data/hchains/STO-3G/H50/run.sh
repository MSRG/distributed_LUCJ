#!/bin/bash
#SBATCH --time=7-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=64
#SBATCH --mem=0   # use full node memory
#SBATCH --job-name="HCI/STO-3G/H50"
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J


echo 'About to run python file'
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
module load openblas
source /lustre09/project/6004825/gjones/ENV/bin/activate
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH

echo "slurm cpus per task: $SLURM_CPUS_PER_TASK "
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python input.py

echo "File run complete for $NAME."
