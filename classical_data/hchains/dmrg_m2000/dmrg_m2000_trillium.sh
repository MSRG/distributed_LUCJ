#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=dmrg_m2000_H34_H50
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=dmrg_m2000_trillium.o%j
# Arno round 4 (M5/S9): M = 2000 against the M = 1000 chain references, H34 and H50, all three bases.
# Same active-space Hamiltonian as the SQD energies (the 1e6 pittsburgh LUCJ FCIDUMPs).
# The reverse schedule includes M = 1000, so each CSV gives E(2000) - E(1000) and an extrapolated energy.
module load python/3.11 StdEnv/2023 openblas
source $HOME/scratch/dmrg_env/bin/activate
export XDG_CACHE_HOME=/scratch/gjones/.cache
cd $HOME/scratch/distributed_LUCJ/classical_data/hchains/dmrg_m2000
EXP=$HOME/scratch/distributed_LUCJ/experiments
i=0
for n in H34 H50; do for b in STO-3G cc-pVDZ cc-pVTZ; do
  lo=$((i*32)); hi=$((lo+31))
  scr=/scratch/gjones/dmrg_scratch/${n}_${b}; mkdir -p $scr
  OMP_NUM_THREADS=32 taskset -c $lo-$hi python ../../dmrg_extrapolate.py \
      $EXP/$n/$b/L1/1000000_${n}_${b}_L1_real_ibm_pittsburgh_LUCJ_FCIDUMP dmrg_${n}_${b}_M2000.csv \
      --max-m 2000 --reverse 2000,1500,1000,750,500 --threads 32 --mem-gb 100 --scratch $scr \
      > dmrg_${n}_${b}_M2000.log 2>&1 &
  i=$((i+1))
done; done
wait
echo "All six DMRG runs finished."
