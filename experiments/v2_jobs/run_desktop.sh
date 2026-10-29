#!/bin/bash
# Run v2 reprocessing jobs on the desktop: one post_process.py per line of $1, $2 at a time.
# Skips jobs whose v2 JSON already exists, so it can be restarted.
set -u
list=$1; par=${2:-4}
cd "$(dirname "$0")/.."
source ~/miniconda3/etc/profile.d/conda.sh && conda activate LUCJ
export PYTHONPATH=$HOME/distributed_LUCJ OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 SLURM_NTASKS=1
one() {
    py=$1; log=v2_jobs/desktop_logs/$(basename "${py%.py}").log
    out=$(grep -oP "(?<=^new_energy_file = ').*(?=')" "$py")
    [ -e "$out" ] && { echo "skip $py"; return; }
    start=$(date +%s)
    if python "$py" > "$log" 2>&1; then s=ok; else s=FAILED; fi
    echo "$(date '+%F %T') $s $(( $(date +%s) - start ))s $py"
}
export -f one
xargs -a "$list" -P "$par" -I{} bash -c 'one "$@"' _ {}
