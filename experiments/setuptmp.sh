#!/bin/bash
module load CCconfig gcc/12.3 libfabric/1.18.0 openmpi/4.1.5 StdEnv/2023 symengine/0.14.0 gentoo/2023 hwloc/2.9.1 pmix/4.2.4 flexiblas/3.3.1 python/3.10 gcccore/.12.3 ucx/1.14.1 ucc/1.2.0 imkl/2023.2.0 cmake/3.31.0 rust



virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /home/gjones/projects/def-jacobsen/gjones/distributed_LUCJ/


export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=$HOME/.local/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK
