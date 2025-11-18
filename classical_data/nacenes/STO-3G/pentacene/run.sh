#!/bin/bash
#SBATCH --time=0-4:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --mem-per-cpu=2000M
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J

# Note: Slurm directives are parsed before variable expansion
# So you can't use $NAME here directly.
# Instead, set the job name dynamically below:

if [ -z "$NAME" ]; then
    NAME="unnamed_job"
fi

echo "Job name: $NAME"
scontrol update JobId=$SLURM_JOB_ID JobName="${NAME##*/}"  # sets Slurm job name dynamically

echo 'About to run python file'
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
source /lustre09/project/6004825/gjones/ENV/bin/activate

echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python input.py

echo "File run complete for $NAME."

