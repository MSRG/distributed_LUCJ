#!/bin/bash
while IFS= read -r file; do
    if [[ -f "$file" ]]; then
        sed -i \
            -e 's/--cpus-per-task=32/--cpus-per-task=64/' \
            -e 's/--mem-per-cpu=5GB/--mem-per-cpu=3GB/' \
            -e 's/export OMP_NUM_THREADS=32/export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK/' \
            "$file"
        echo "Updated: $file"
    else
        echo "WARNING: File not found: $file"
    fi
done < failedtoday.txt
