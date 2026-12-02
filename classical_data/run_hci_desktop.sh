#!/bin/bash
# Run variational HCI cutoff reruns on the desktop: each line of $1 is "<case dir> <cutoff>".
# Skips cases whose Energy_hci_<cutoff>.csv already exists; each run is capped at $MEM_CAP memory.
set -u
cd "$(dirname "$0")"
top=$(pwd)
source ~/miniconda3/etc/profile.d/conda.sh && conda activate LUCJ
export PYTHONPATH=$HOME/distributed_LUCJ OMP_NUM_THREADS=1
export PATH=/opt/openmpi-3.1.6/bin:$PATH
export LD_LIBRARY_PATH=$HOME/qiskit-addon-dice-solver/qiskit_addon_dice_solver/bin:/opt/openmpi-3.1.6/lib
export DLUCJ_DICE_LAUNCHER=/opt/openmpi-3.1.6/bin/mpirun
export SLURM_NTASKS=${NRANKS:-8}
MEM_CAP=${MEM_CAP:-54G}
while read -r dir cutoff; do
    [ -z "$dir" ] && continue
    cd "$top/$dir"
    if [ -s "Energy_hci_$cutoff.csv" ]; then echo "skip $dir $cutoff"; continue; fi
    start=$(date +%s)
    if systemd-run --user --scope -q -p MemoryMax=$MEM_CAP -p MemorySwapMax=0 \
        python ../../../hci_cutoff_rerun.py "$cutoff" < /dev/null > "hci_${cutoff}_desktop.log" 2>&1 && [ -s "Energy_hci_$cutoff.csv" ]; then s=ok; else s=FAILED; fi
    echo "$(date '+%F %T') $s $(( $(date +%s) - start ))s $dir $cutoff"
done < "$1"
