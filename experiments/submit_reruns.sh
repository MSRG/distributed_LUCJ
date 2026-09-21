#!/bin/bash
# Submit the jobs listed in rerun_manifest.txt (written by postprocess_fulqrum_cluster.py),
# skipping any job whose exact name is already queued/running.
#
#   ./submit_reruns.sh          # submit
#   ./submit_reruns.sh --dry    # only print what would be submitted / skipped
set -u
cd "$(dirname "$0")"
DRY=0; [ "${1:-}" = "--dry" ] && DRY=1

# full (untruncated) names of my queued/running jobs
running=$(squeue -u "$USER" -h -o "%j" 2>/dev/null | sort -u)

sub=0; skip=0
while read -r script; do
    [ -z "$script" ] && continue
    name=$(grep -m1 -oP '(?<=--job-name=")[^"]+' "$script")
    if grep -qxF "$name" <<< "$running"; then
        echo "SKIP (already queued/running): $name"; skip=$((skip+1)); continue
    fi
    if [ $DRY -eq 1 ]; then echo "WOULD SUBMIT: $script"; else sbatch "$script"; fi
    sub=$((sub+1))
done < rerun_manifest.txt
echo "submitted/would-submit: $sub   skipped: $skip"
