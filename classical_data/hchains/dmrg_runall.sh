#!/bin/bash
# Define the root directory
topdir=$(pwd)

# Parse optional flag: -m/--max-h N  -> only process H-chains up to length N
max_h=""
while [ $# -gt 0 ]; do
    case "$1" in
        -m|--max-h)
            max_h="$2"
            shift 2
            ;;
        --max-h=*)
            max_h="${1#*=}"
            shift
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

if [ -n "$max_h" ] && ! [[ "$max_h" =~ ^[0-9]+$ ]]; then
    echo "Error: --max-h must be a positive integer (got '$max_h')" >&2
    exit 1
fi

# 1. Map out basis set size hierarchy (smallest to largest)
# Update this list if you add other basis sets (e.g., cc-pVDZ, cc-pVTZ)
basis_sets=("STO-3G" "cc-pVDZ" "cc-pVTZ")

# 2. Iterate through basis sets in the specific order defined above
for basis in "${basis_sets[@]}"; do
    # Check if the basis set folder actually exists (case-insensitive check)
    basis_dir=$(find . -maxdepth 1 -type d -iname "${basis}" | head -n 1)
    [ -z "$basis_dir" ] && continue

    echo "=== Processing Basis Set: $basis ==="

    # 3. Find H-chain directories inside, strip the 'H', and sort them strictly numerically
    mapfile -t sorted_h_dirs < <(
        find "$basis_dir" -maxdepth 1 -type d -name "H*" \
            | awk -F'/H' '{print $2, $0}' \
            | sort -n -k1,1 \
            | awk '{print $2}'
    )

    for dirpath in "${sorted_h_dirs[@]}"; do
        # Extract the chain length (the number after the final /H)
        n_h="${dirpath##*/H}"

        # Skip if it's above the requested max
        if [ -n "$max_h" ] && [ "$n_h" -gt "$max_h" ] 2>/dev/null; then
            continue
        fi

        # Check if the expected dmrg*py file actually exists in this folder
        if ls "${dirpath}"/dmrg*py >/dev/null 2>&1; then
            cd "$dirpath" || { echo "Cannot cd to $dirpath"; continue; }

            echo "Submitting from $PWD"
            python dmrg_input.py

            cd "$topdir" || exit
        fi
    done
done
