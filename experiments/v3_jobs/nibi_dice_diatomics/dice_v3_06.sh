#!/bin/bash
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name=dice_v3_06
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --mem-per-cpu=4G
#SBATCH --output=v3_jobs/nibi_dice_diatomics/dice_v3_06.o%j
#SBATCH --error=v3_jobs/nibi_dice_diatomics/dice_v3_06.e%j

module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source /home/gjones/scratch/tmp_env/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SOLVERS=dice
export DLUCJ_DICE_LAUNCHER="srun --mpi=pmix --overlap" DLUCJ_DICE_ATTEMPTS=3 UCX_TLS=self,sm
export OMPI_MCA_btl_vader_backing_directory=/dev/shm
cd /home/gjones/scratch/distributed_LUCJ/experiments
export PYTHONPATH=/home/gjones/scratch/distributed_LUCJ:$PYTHONPATH
for f in v3_jobs/nibi_dice_diatomics/v3dice_BeBe_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeN_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BN_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_CLi_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_FLi_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_HO_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_NO_STO-3G_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeBe_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeN_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BN_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_CLi_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_FLi_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_HO_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_NO_cc-pVDZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeBe_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeN_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BN_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_CLi_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_FLi_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_HO_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_NO_cc-pVTZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeBe_cc-pVQZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BeN_cc-pVQZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_BN_cc-pVQZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_CLi_cc-pVQZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_FLi_cc-pVQZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_HO_cc-pVQZ_L1.py v3_jobs/nibi_dice_diatomics/v3dice_NO_cc-pVQZ_L1.py; do
    echo "== $f"
    python $f || echo "FAILED $f"
done
echo done
