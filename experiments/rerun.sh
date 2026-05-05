#!/bin/bash
filename="5_5_26_runs.txt"
bash check_error.sh > "$filename"
python3 generate_fix_scripts.py "$filename"
awk '/doubling mem-per-cpu/ {getline; print}' resubmit_fixed.sh | while read -r line; do
   # $line now holds "sbatch fixed_scripts/filename.sh"

   # Extract just the filename (the 2nd word)
   script_path=$(echo "$line" | awk '{print $2}')

   echo "Moving $script_path to current directory..."
   mv "$script_path" .

   # Get just the filename without the 'fixed_scripts/' prefix
   script_name=$(basename "$script_path")

   echo "Submitting $script_name..."
   sbatch "$script_name"
done

