#!/bin/bash
module load python/3.11.2

module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas
echo "Modules loaded"
virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /home/gjones/projects/def-jacobsen/gjones/distributed_LUCJ/

echo "Pip loaded"
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH

