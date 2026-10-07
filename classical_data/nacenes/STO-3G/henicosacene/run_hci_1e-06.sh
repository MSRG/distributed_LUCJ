#!/bin/bash
#SBATCH --time=5-00:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=96
#SBATCH --mem-per-cpu=7GB
#SBATCH --job-name="HCI1e-06/STO-3G/henicosacene"
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J

module load python/3.10
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

# primme (a dlucj dependency, built from source) links against -llapack -lblas at build time, which needs
# LIBRARY_PATH (not just LD_LIBRARY_PATH, which is runtime-only), and must be set before the pip installs below.
export LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1

virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /home/gjones/scratch/distributed_LUCJ/

echo "Running in directory: $(pwd)"
python ../../../hci_cutoff_rerun.py 1e-06 2>&1 | tee hci_1e-06.log
echo "HCI 1e-06 complete for STO-3G/henicosacene."
