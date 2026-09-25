#!/bin/bash
#SBATCH --time=0-1:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2GB
#SBATCH --job-name="DMRGfcidump/diatomics"
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J

# Reruns every case in dmrg_rerun_list.csv with dmrg_fcidump_rerun.py (C1, SU(2) DMRG on the circuit FCIDUMP).
# Each case takes ~1-2 s on a laptop, so this runs fine locally too:
#     bash run_dmrg_fcidump_reruns.sh            # from classical_data/diatomics/, needs pyscf + block2
# On the cluster:
#     sbatch run_dmrg_fcidump_reruns.sh
# Then: python collect_dmrg_fcidump.py (dry run), python collect_dmrg_fcidump.py --write

cd "$(dirname "$0")" 2>/dev/null || true
if [ -n "$SLURM_JOB_ID" ]; then
    cd "$SLURM_SUBMIT_DIR"
    module load StdEnv/2023 python/3.11 openmpi hdf5 openblas
    virtualenv --no-download "$SLURM_TMPDIR/env"
    source "$SLURM_TMPDIR/env/bin/activate"
    pip install --no-index --upgrade pip
    pip install pyscf pandas 'block2==0.5.3'
    export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$SLURM_TMPDIR/env/lib:$LD_LIBRARY_PATH
    export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}

tail -n +2 dmrg_rerun_list.csv | cut -d, -f1,2 | while IFS=, read -r basis mol; do
    echo "=== $basis $mol"
    python dmrg_fcidump_rerun.py "$basis" "$mol" > "$basis/$mol/dmrg_fcidump_rerun.log" 2>&1 \
        && tail -n 1 "$basis/$mol/dmrg_fcidump_rerun.log" \
        || echo "FAILED: see $basis/$mol/dmrg_fcidump_rerun.log"
    rm -rf "$basis/$mol/dmrg_scratch"
done
