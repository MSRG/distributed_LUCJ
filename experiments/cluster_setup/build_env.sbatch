#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=build_env_dlucj
#SBATCH --time=0-01:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=build_env_dlucj.o%j
set -e
BASE=$SLURM_SUBMIT_DIR; cd $BASE
module load StdEnv/2023 python/3.11 openmpi symengine rust hdf5 openblas
rm -rf env_distributed_LUCJ
virtualenv --no-download env_distributed_LUCJ
source env_distributed_LUCJ/bin/activate
pip install --no-index --upgrade pip setuptools wheel
pip install --no-index --find-links $BASE/wheels -r $BASE/req_dlucj.txt
(cd fulqrum && FQ_BUILD_PARALLEL=$SLURM_CPUS_PER_TASK pip install --no-index --no-build-isolation .)
cd $BASE/distributed_LUCJ
PYTHONPATH=$BASE/distributed_LUCJ python -c "import fulqrum, qiskit_addon_sqd, pyscf, ffsim, primme, dlucj.generallucj, dlucj.fulqum_sqd; print('ENV OK')"
