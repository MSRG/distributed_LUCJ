#!/bin/bash
#SBATCH --time=5-00:00:00
#SBATCH --account=def-jacobsen
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=700G
#SBATCH --job-name="DMRGextrap/STO-3G/undecacene"
#SBATCH --error=dmrg_extrap.e%J
#SBATCH --output=dmrg_extrap.o%J

# Convergence check of dmrg_Energy.csv (pyscf dmrgci, maxM=1000), which lies 55 mEh above variational HCI(1e-5) for undecacene.
# 25954063/4 (64 cpus x 4GB, block2 stack 205 GB) were OOM-killed entering M=3000; stack 450 GB in a 700G job leaves room for the rest.
set -euo pipefail

module load python/3.11
module load StdEnv/2023
module load openmpi
module load hdf5
module load openblas
source /home/gjones/scratch/tmp_env/bin/activate
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
python ../../../dmrg_extrapolate.py ../../../../experiments/undecacene/STO-3G/L1/1000000_undecacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_FCIDUMP dmrg_extrap_M4000.csv --max-m 4000 --mem-gb 450
echo "DMRG extrapolation complete for STO-3G/undecacene."
