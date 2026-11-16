#!/bin/bash
#SBATCH --time=5-00:00:00
#SBATCH --account=def-jacobsen
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=1500G
#SBATCH --job-name="DMRGextrap/STO-3G/dodecacene"
#SBATCH --error=dmrg_extrap.e%J
#SBATCH --output=dmrg_extrap.o%J

# Convergence check of dmrg_Energy.csv (pyscf dmrgci, maxM=1000), which lies 55 mEh above variational HCI(1e-5) for undecacene.
# 25954063/4 (64 cpus x 4GB, block2 stack 205 GB) were OOM-killed entering M=3000; stack 450 GB in a 700G job leaves room for the rest.
# 25982044 (700G, stack 450 GB) was OOM-killed in the first M=4000 sweep after 9.7 h; resubmitted 2026-11-16 at 1500G with stack 900 GB.
set -euo pipefail

module load python/3.11
module load StdEnv/2023
module load openmpi
module load hdf5
module load openblas
source /home/gjones/scratch/tmp_env/bin/activate
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
python ../../../dmrg_extrapolate.py ../../../../experiments/dodecacene/STO-3G/L1/1000000_dodecacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_FCIDUMP dmrg_extrap_M4000.csv --max-m 4000 --mem-gb 900
echo "DMRG extrapolation complete for STO-3G/dodecacene."
