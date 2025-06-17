#!/bin/bash
#SBATCH --time=0-10:00 # D-HH:MM
#SBATCH --account=def-jacobsen
#SBATCH --mem=249G
#SBATCH --cpus-per-task=5

echo 'About to load python module'
module load python/3.12 symengine/0.13
echo 'About to start virtual environment'
virtualenv --no-download $SLURM_TMPDIR/env
echo 'Specifying source'
source $SLURM_TMPDIR/env/bin/activate
echo 'Updating pip?'
pip install --no-index --upgrade pip
echo 'About to install dependencies'
pip install --no-index -r reqs.txt 
echo 'Installed all dependencies'

echo 'About to run python file'
python run_H26.py
echo 'File run.'
