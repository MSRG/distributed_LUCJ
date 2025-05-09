#!/bin/bash
#SBATCH -t 1-00:00:00
#SBATCH -J ExampleName
#SBATCH -N 1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=500
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --error=ExampleName.e%J
#SBATCH --output=ExampleName.o%J

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

module load apptainer

echo "Starting on $(hostname) with $OMP_NUM_THREADS threads"
apptainer exec -C -B $(pwd) path/to/sif/name.sif /opt/miniconda/bin/executable $(pwd)/ExampleName.py  > $(pwd)/ExampleName.out 2>&1
echo "Finished"
