#!/bin/bash
#SBATCH --time=7-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="'dLUCJ/STO-3G/dodecacene'"
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=1000G
#SBATCH --error=dodecacene_STO-3G_L1_real_ibm_quebec_dLUCJ_post_process.e%J
#SBATCH --output=dodecacene_STO-3G_L1_real_ibm_quebec_dLUCJ_post_process.o%J



echo 'About to run python file'
module load python/3.11.2

module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /home/gjones/projects/def-jacobsen/gjones/distributed_LUCJ/


export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python dodecacene_STO-3G_L1_real_ibm_quebec_dLUCJ_post_process.py

echo "File run complete for $NAME."
