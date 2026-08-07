#!/bin/bash
# restartfailed.sh
#
# Parses a seff-style error log (e.g. error.txt), finds jobs that died with
# State: OUT_OF_MEMORY, doubles --cpus-per-task in the matching *_run.sh
# (capped at MAX_CPUS), fixes OMP_NUM_THREADS to track $SLURM_CPUS_PER_TASK,
# and resubmits via sbatch.
#
# Memory on Nibi is tied to cores via --mem-per-cpu, so a job that already
# hit 100% Memory Efficiency needs more cores, not a bigger --mem.
#
# Usage:
#   ./restartfailed.sh [-d run_script_dir] [-e error_log] [-m max_cpus] [-n]
#
#   -d   Directory containing the *_run.sh scripts (default: current dir)
#   -e   Path to the seff error log to parse (default: error.txt)
#   -m   Max --cpus-per-task to cap at (default: 192, Nibi's core count/node)
#   -n   Dry run: show what would change/submit, don't touch files or sbatch

set -euo pipefail

RUNDIR="."
ERRLOG="error.txt"
MAX_CPUS=192
DRY_RUN=0

while getopts "d:e:m:n" opt; do
    case "$opt" in
        d) RUNDIR="$OPTARG" ;;
        e) ERRLOG="$OPTARG" ;;
        m) MAX_CPUS="$OPTARG" ;;
        n) DRY_RUN=1 ;;
        *) echo "Usage: $0 [-d run_script_dir] [-e error_log] [-m max_cpus] [-n]"; exit 1 ;;
    esac
done

if [[ ! -f "$ERRLOG" ]]; then
    echo "Error log not found: $ERRLOG" >&2
    exit 1
fi

if [[ ! -d "$RUNDIR" ]]; then
    echo "Run script directory not found: $RUNDIR" >&2
    exit 1
fi

# Extract job base names for entries with State: OUT_OF_MEMORY.
# "Processing:" line gives us <base>_post_process.e<jobid>; strip that
# suffix to get the base name shared with the run.sh file.
mapfile -t OOM_BASES < <(
    awk '
        /^Processing:/ { name=$2 }
        /^State: OUT_OF_MEMORY/ { print name }
    ' "$ERRLOG" | sed -E 's/_post_process\.e[0-9]+$//' | sort -u
)

if [[ ${#OOM_BASES[@]} -eq 0 ]]; then
    echo "No OUT_OF_MEMORY jobs found in $ERRLOG."
    exit 0
fi

echo "Found ${#OOM_BASES[@]} OOM job(s) in $ERRLOG."
[[ $DRY_RUN -eq 1 ]] && echo "(dry run — no files will be modified, nothing will be submitted)"
echo

RESUBMITTED=0
SKIPPED=0
MISSING=0

for base in "${OOM_BASES[@]}"; do
    runsh="$RUNDIR/${base}_run.sh"

    if [[ ! -f "$runsh" ]]; then
        echo "[MISSING] $runsh not found — skipping"
        MISSING=$((MISSING + 1))
        continue
    fi

    current_cpus=$(grep -oP '(?<=#SBATCH --cpus-per-task=)\d+' "$runsh" || true)
    if [[ -z "$current_cpus" ]]; then
        echo "[SKIP] Could not find --cpus-per-task in $runsh — skipping"
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    if [[ "$current_cpus" -ge "$MAX_CPUS" ]]; then
        echo "[SKIP] $base already at cpus-per-task=$current_cpus (>= cap $MAX_CPUS)."
        echo "       This job OOM'd at the memory ceiling for this cluster; it needs"
        echo "       a smaller batch/shots setting or a bigmem partition, not more cores."
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    new_cpus=$(( current_cpus * 2 ))
    if [[ "$new_cpus" -gt "$MAX_CPUS" ]]; then
        new_cpus=$MAX_CPUS
    fi

    echo "[FIX] $base: cpus-per-task $current_cpus -> $new_cpus"

    if [[ $DRY_RUN -eq 1 ]]; then
        RESUBMITTED=$((RESUBMITTED + 1))
        continue
    fi

    # Back up original before editing (only if no backup already exists).
    [[ -f "${runsh}.bak" ]] || cp "$runsh" "${runsh}.bak"

    sed -i "s/^#SBATCH --cpus-per-task=${current_cpus}$/#SBATCH --cpus-per-task=${new_cpus}/" "$runsh"

    # Fix hardcoded OMP_NUM_THREADS so it tracks the new core count instead
    # of silently under-parallelizing (the other *_NUM_THREADS exports
    # already use $SLURM_CPUS_PER_TASK).
    sed -i 's/^export OMP_NUM_THREADS=[0-9]\+$/export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK/' "$runsh"

    jobid=$(sbatch --parsable "$runsh")
    echo "       -> submitted as job $jobid"
    RESUBMITTED=$((RESUBMITTED + 1))
done

echo
echo "Done. Resubmitted: $RESUBMITTED | Skipped (at cap/unparsable): $SKIPPED | Missing run.sh: $MISSING"
