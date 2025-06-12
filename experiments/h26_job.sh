#!/bin/bash
#SBATCH --time=0-0:10 # D-HH:MM
#SBATCH --account=def-jacobsen
#SBATCH --mem=1G
#SBATCH --cpus-per-task=5

module load python/3.12 symengine/0.13
virtualenv --no-download --clear ~/ENV && source ~/ENV/bin/activate
pip wheel --no-deps git+https://github.com/pyscf/dmrgscf.git
pip install --no-index ffsim jax==0.5.1 matplotlib networkx numpy pandas pyscf ~/pyscf_dmrgscf-0.1.0*.whl qiskit~=2.0.0 qiskit_addon_cutting==0.10.0 qiskit_addon_sqd==0.10.0 qiskit_aer qiskit_ibm_runtime seaborn tqdm 
python -c 'import ffsim,qiskit'
pip intall joblib

python run_H26.py

deactivate 
rm -r ~/ENV