#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=740G
#SBATCH --time=7-00:00:00
#SBATCH --output=dmrg_m2000_fir_%x.o%j
# Arno round 4 (M5/S9): M = 2000 against the M = 1000 chain references, one system per full Fir node.
# Replaces Trillium 2921620, which hit the 24 h limit with six runs sharing one node (H34 only reached M = 500).
# Usage: sbatch --job-name=dmrg2000_H34_STO-3G dmrg_m2000_fir.sh H34 STO-3G
# Same active-space Hamiltonian as the SQD energies (the 1e6 pittsburgh LUCJ FCIDUMPs).
set -e
n=$1; b=$2
module load python/3.11 StdEnv/2023 openblas
# block2 env built on the compute node from the Alliance wheelhouse (same versions as Trillium's dmrg_env)
python -m venv $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index -q block2==0.5.3 pyscf numpy scipy pandas h5py psutil
export XDG_CACHE_HOME=/scratch/gjones/.cache OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
cd $HOME/scratch/distributed_LUCJ/classical_data/hchains/dmrg_m2000
EXP=$HOME/scratch/distributed_LUCJ/experiments
python ../../dmrg_extrapolate.py \
    $EXP/$n/$b/L1/1000000_${n}_${b}_L1_real_ibm_pittsburgh_LUCJ_FCIDUMP dmrg_${n}_${b}_M2000.csv \
    --max-m 2000 --reverse 2000,1500,1000,750,500 --threads $SLURM_CPUS_PER_TASK --mem-gb 600 --scratch $SLURM_TMPDIR/dmrg \
    > dmrg_${n}_${b}_M2000_fir.log 2>&1
echo "done $n $b"
