#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import pandas as pd
import numpy as np
import os, json
from shutil import move
import seaborn as sns
import matplotlib.pyplot as plt
from dlucj.generallucj import LUCJ
from itertools import product
from qiskit import qpy
from glob import glob
from tqdm import tqdm
from math import comb
import socket



# In[ ]:


h2n_params = pd.read_excel("h2n_parameters.xlsx",index_col=0)
hchaindf = pd.read_csv("GMJ_hchains.csv",index_col=0)
# hchaindf.columns = ['molecule','basis','layers','distributed','jobid']
h2n_params['2n'] = [int(os.path.basename(i).replace("H","").replace(".xyz","")) for i in h2n_params['structure']]


# In[ ]:


h2n_params


# In[ ]:


updated_hchains = pd.read_excel("best_Hchains.xlsx",index_col=0).reset_index(drop=True)


# In[ ]:


updated_hchains.loc[updated_hchains['Deviation'].abs()>=1.6]


# In[ ]:


input_template = """\
import pandas as pd
import numpy as np
import os, json
from shutil import move
import seaborn as sns
import matplotlib.pyplot as plt
from dlucj.generallucj import LUCJ
from itertools import product
from qiskit import qpy
from glob import glob
from tqdm import tqdm

structure = {structure!r}
basis = {basis!r}
active_space = {active_space}
sym = {sym!r}
spin_sq = {spin_sq}
charge = {charge}
n_froz = {n_froz}
distributed = {distributed}
layers = {layers}

n_jobs = os.environ.get("SLURM_NTASKS")
print("SLURM_NTASKS",n_jobs)
name = os.path.basename(structure).replace(".xyz","")

name_basis_path = os.path.join(name,basis)

if os.path.exists(name) is False:
    os.mkdir(name)
if os.path.exists(name_basis_path) is False:
    os.mkdir(name_basis_path)

name_basis_layer_path = os.path.join(name_basis_path,f"L{{layers}}")
if os.path.exists(name_basis_layer_path) is False:
    os.mkdir(name_basis_layer_path)

print(distributed, layers)
if distributed:
    pattern = 'alltoall'
    counts = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_dLUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_dLUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_dLUCJ_energy_5000spb_10maxiter_5batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_dLUCJ_SCI_5000spb_10maxiter_5batches")
else:
    pattern = 'heavyhex'
    counts = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_LUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_LUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_LUCJ_energy_5000spb_10maxiter_5batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{{name}}_{{basis}}_L{{layers}}_real_ibm_quebec_LUCJ_SCI_5000spb_10maxiter_5batches")

initlucj = LUCJ(structure, 
                basis,
                sym, 
                n_froz=n_froz, 
                active_space=active_space, 
                n_electrons=None, 
                n_orbitals=None, 
                spin_sq=spin_sq, 
                charge=charge, 
                pattern=pattern, 
                layers=1,
                device='real',
                shots=10_000, 
                optimization_level=3, 
                channel='ibm_quantum_platform',
                instance="crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:dfaa8f95-7d7a-4bd4-b0e8-522617538979::",
                distributed=distributed, 
                backend_name='ibm_quebec', 
                samples_per_batch=5000,
                max_iterations=10,
                num_batches=5,
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                verbose=True)

print(name, basis, distributed, layers)
if os.path.exists(counts) is True:
    out, general_name = initlucj(runjobs=False, postprocess=True, bitarraypath=counts)
    finalE = initlucj.nuclear_repulsion_energy + out[-1][-1].energy
    subspace_dimension = out[-1][-1].sci_state.ci_strs_a.size * out[-1][-1].sci_state.ci_strs_b.size
    out[-1][-1].sci_state.save(save_SCI)
    with open(save_energy, 'w') as f:
        for i in name, basis, distributed, layers,subspace_dimension, finalE:
            f.writelines(f"{{i}}\\n")"""



slurm_template_rorqual = """\
#!/bin/bash
#SBATCH --time=7-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="{job_id!r}"
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=1000G
#SBATCH --error={input_name}.e%J
#SBATCH --output={input_name}.o%J



echo 'About to run python file'
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
module load openblas
source /lustre09/project/6004825/gjones/ENV/bin/activate
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python {input_name}.py

echo "File run complete for $NAME."
"""



slurm_template_nibi = """\
#!/bin/bash
#SBATCH --time=1-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="{job_id!r}"
#SBATCH --nodes=2
#SBATCH --ntasks=96
#SBATCH --ntasks-per-node=48
#SBATCH --cpus-per-task=2
#SBATCH --mem=0
#SBATCH --error={input_name}.e%J
#SBATCH --output={input_name}.o%J
set -euo pipefail
 
echo "Job ${SLURM_JOB_ID} starting on $(hostname) at $(date)"
echo "Nodes: ${SLURM_JOB_NUM_NODES}  Tasks: ${SLURM_NTASKS}  CPUs/task: ${SLURM_CPUS_PER_TASK}"
 
module purge
module load StdEnv/2023
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
module load openblas
 
echo "TEMP DIR: $SLURM_TMPDIR"
virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /scratch/gjones/distributed_LUCJ/
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
 
# Threading: give each MPI rank 2 OMP threads for BLAS (two-body contractions).
# Hard-cap everything else at the same value so no library spawns hidden pools.
# cpus-per-task=2 above tells SLURM to reserve 2 physical cores per rank,
# so these threads have cores to land on.
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
export NUMEXPR_NUM_THREADS=2
export OMP_PLACES=cores
export OMP_PROC_BIND=close      # keep OMP threads on cores near their rank
 
# Prevent OpenMPI from oversubscribing beyond the SLURM-allocated slots
export OMPI_MCA_rmaps_base_oversubscribe=0

python {input_name}.py

echo "File run complete for $NAME."
"""


# In[ ]:


# rows = []
# for i in glob("H50/*/*/*jobid.txt"):
#     molecule, basis, layers = i.split('/')[0:3]
#     layers = int(layers.strip('L'))
#     if 'dlucj' in i.lower():
#         distributed = True
#     else:
#         distributed = False

#     with open(i,'r') as f:
#         jobid = f.readlines()
#     if type(jobid) is list:
#         jobid = jobid[0]

#     rows.append({
#         'molecule': molecule,
#         'basis': basis,
#         'layers': layers,
#         'distributed': distributed,
#         'jobid': jobid,
#     })

# updated = pd.DataFrame(rows, columns=hchaindf.columns)
# pd.concat([hchaindf,updated]).reset_index(drop=True).to_csv("GMJ_hchains.csv")


# In[ ]:


hostname = socket.gethostname()


# In[ ]:


h2n_params


# In[ ]:


for _, row in updated_hchains[updated_hchains['Deviation'].abs() >= 1.6].iterrows():
    rowdict = row.to_dict()
    name = rowdict['Name']
    basis = rowdict['Basis Set']
    distributed = bool(rowdict['Distributed'])
    layers = int(rowdict['Layers'])
    n2 = int(rowdict['2n'])

    # Look up molecular parameters from h2n_params
    params = h2n_params[(h2n_params['2n'] >= 18)&(h2n_params['basis']==basis)].copy()

    try:
        param_row = params[params['structure'].str.contains(name)].iloc[0]
        structure = param_row['structure']
        sym = param_row['sym']
        spin_sq = param_row['spin_sq']
        charge = param_row['charge']
        n_froz = param_row['n_froz']
        active_space = param_row['active_space']

        device = 'real'
        backend_name = 'ibm_quebec'

        name_basis_path = os.path.join(name, basis)
        name_basis_layer_path = os.path.join(name_basis_path, f"L{layers}")

        if distributed:
            general_name = f"{name}_{basis}_L{layers}_{device}_{backend_name}_dLUCJ"
            save_energy = os.path.join(name_basis_layer_path, f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_energy_5000spb_10maxiter_5batches.txt")
            job_id = f"dLUCJ/{basis}/{name}"
        else:
            general_name = f"{name}_{basis}_L{layers}_{device}_{backend_name}_LUCJ"
            save_energy = os.path.join(name_basis_layer_path, f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_energy_5000spb_10maxiter_5batches.txt")
            job_id = f"LUCJ/{basis}/{name}"

        energy_path = os.path.join(name_basis_layer_path, general_name + "_energy.txt")

        with open(f"{general_name}_post_process.py", "w") as f:
            f.write(input_template.format(
                structure=structure,
                basis=basis,
                active_space=active_space,
                sym=sym,
                spin_sq=spin_sq,
                charge=charge,
                n_froz=n_froz,
                distributed=distributed,
                layers=layers
            ))

        with open(f"{general_name}_run.sh", "w") as f:
            if 'nibi' in hostname:
                f.write(slurm_template_nibi.format(
                    job_id=job_id,
                    input_name=f"{general_name}_post_process"
                ))
            elif 'rorqual' in hostname:
                f.write(slurm_template_rorqual.format(
                    job_id=job_id,
                    input_name=f"{general_name}_post_process"
                ))
            else:
                print(f"Not implemented on {hostname}")

        os.chmod(f"{general_name}_run.sh", 0o755)
    except IndexError as e:
        print(f"{name}")


# In[ ]:


dodecacenedf = pd.read_csv("GMJ_dodecacene.csv")
undecacenedf = pd.read_csv("GMJ_undecacene.csv")
nacenes = pd.read_excel("nacenes_parameters.xlsx",index_col=0)
nacenes['name'] = [os.path.basename(i).replace('.xyz','') for i in nacenes['structure']]
subnacenes = nacenes[(nacenes['name'].isin(['dodecacene','undecacene']))&(nacenes['basis']=='STO-3G')]
nacene_data = pd.concat([dodecacenedf[dodecacenedf['layers']==1],undecacenedf[undecacenedf['layers']==1]])


# In[ ]:


nacene_data


# In[ ]:


for _, row in subnacenes.iterrows():
    rowdict = row.to_dict()
    structure = rowdict['structure']
    basis = rowdict['basis']
    sym = rowdict['sym']
    spin_sq = rowdict['spin_sq']
    charge = rowdict['charge']
    n_froz = rowdict['n_froz']
    active_space = rowdict['active_space']

    name = os.path.basename(structure).replace(".xyz","")

    for _, rowchain in tqdm(nacene_data[nacene_data['molecule'] == name].iterrows()):
        rowchaindict = rowchain.to_dict()

        name = rowchaindict['molecule']
        layers = 1
        distributed = bool(rowchaindict['distributed'])

        device = 'real'
        backend_name = 'ibm_quebec'

        name_basis_path = os.path.join(name,basis)
        name_basis_layer_path = os.path.join(name_basis_path,f"L{layers}")    
        if distributed:
            general_name = f"{name}_{basis}_L{layers}_{device}_{backend_name}_dLUCJ"
            save_energy = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_dLUCJ_energy_5000spb_10maxiter_5batches.txt")
            job_id=f"dLUCJ/{basis}/{name}"
        else:
            general_name = f"{name}_{basis}_L{layers}_{device}_{backend_name}_LUCJ"
            save_energy = os.path.join(name_basis_layer_path,f"{name}_{basis}_L{layers}_real_ibm_quebec_LUCJ_energy_5000spb_10maxiter_5batches.txt")
            job_id=f"LUCJ/{basis}/{name}"

        energy_path = os.path.join(name_basis_layer_path,general_name+"_energy.txt")
        # if not os.path.exists(energy_path):

        with open(f"{general_name}_post_process.py", "w") as f:
            f.write(input_template.format(
                structure=structure,
                basis=basis,
                active_space=active_space,
                sym=sym,
                spin_sq=spin_sq,
                charge=charge,
                n_froz=n_froz,
                distributed=distributed,
                layers=layers
            ))

        # Write run.sh
        with open(f"{general_name}_run.sh", "w") as f:
            if 'nibi' in hostname:
                f.write(slurm_template_nibi.format(
                    job_id=job_id,
                    input_name=f"{general_name}_post_process"
                ))
            elif 'rorqual' in hostname:
                f.write(slurm_template_rorqual.format(
                    job_id=job_id,
                    input_name=f"{general_name}_post_process"
                ))
            else:
                print(f"Not implemented on {hostname}")
        # Make run.sh executable
        os.chmod(f"{general_name}_run.sh", 0o755)    


# In[ ]:




