#!/bin/bash
#SBATCH --time=5-00:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=96
#SBATCH --mem-per-cpu=32GB
#SBATCH --job-name="HCI5e-04/STO-3G/henicosacene"
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J

set -euo pipefail

module load python/3.10
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

# primme (a dlucj dependency, built from source) links against -llapack -lblas at build time. On this toolchain
# (gcccore) OpenBLAS only ships libopenblas.so, not liblapack.so/libblas.so under those names -- the netlib-compat
# symlinks only exist under the llvm/intel flexiblas builds, which we don't want to switch to. So symlink them
# ourselves and put that directory first in LIBRARY_PATH (compile-time; LD_LIBRARY_PATH is runtime-only), before
# the pip installs below.
mkdir -p "$SLURM_TMPDIR/blaslibs"
ln -sf "$EBROOTOPENBLAS/lib/libopenblas.so" "$SLURM_TMPDIR/blaslibs/liblapack.so"
ln -sf "$EBROOTOPENBLAS/lib/libopenblas.so" "$SLURM_TMPDIR/blaslibs/libblas.so"
export LIBRARY_PATH=$SLURM_TMPDIR/blaslibs:$EBROOTOPENBLAS/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1

virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /home/gjones/scratch/distributed_LUCJ/

echo "Running in directory: $(pwd)"
python ../../../hci_cutoff_rerun.py 5e-04 2>&1 | tee hci_5e-04.log
echo "HCI 5e-04 complete for STO-3G/henicosacene."
