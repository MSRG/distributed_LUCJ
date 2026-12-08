#!/bin/bash
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name=dice_v3_05
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --mem-per-cpu=4G
#SBATCH --output=v3_jobs/nibi_dice_diatomics/dice_v3_05.o%j
#SBATCH --error=v3_jobs/nibi_dice_diatomics/dice_v3_05.e%j

module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source /home/gjones/scratch/tmp_env/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SOLVERS=dice
export DLUCJ_DICE_LAUNCHER="srun --mpi=pmix --overlap" DLUCJ_DICE_ATTEMPTS=3 UCX_TLS=self,sm
export OMPI_MCA_btl_vader_backing_directory=/dev/shm
cd /home/gjones/scratch/distributed_LUCJ/experiments
export PYTHONPATH=/home/gjones/scratch/distributed_LUCJ:$PYTHONPATH
for f in v3_jobs/nibi_dice_diatomics/v3dice_BC_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BeLi_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BLi_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_CH_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_FH_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_HN_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_NN_STO-3G_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BC_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BeLi_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BLi_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_CH_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_FH_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_HN_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_NN_cc-pVDZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BC_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BeLi_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BLi_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_CH_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_FH_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_HN_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_NN_cc-pVTZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BC_cc-pVQZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BeLi_cc-pVQZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_BLi_cc-pVQZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_CH_cc-pVQZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_FH_cc-pVQZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_HN_cc-pVQZ_L3.py v3_jobs/nibi_dice_diatomics/v3dice_NN_cc-pVQZ_L3.py; do
    echo "== $f"
    python $f || echo "FAILED $f"
done
echo done
