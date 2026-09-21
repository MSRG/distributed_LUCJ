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


data  = ['structure','basis','sym','spin_sq','charge','n_froz','active_space']


# In[ ]:


n_acene_params = pd.read_excel("nacenes_parameters.xlsx",index_col=0)[data]
diatomic_params = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)[data]
h2n_params  = pd.read_excel("h2n_parameters.xlsx",index_col=0)[data]
h2n_params = h2n_params[h2n_params['basis']!='cc-pVQZ']
h2n_params['2n'] = [int(os.path.basename(i).strip("H.xyz")) for i in h2n_params['structure']]


# In[ ]:





# In[ ]:


rerunacene = n_acene_params[(n_acene_params.structure.str.contains("dodeca|undeca|heni|ico"))&(n_acene_params['basis']=='STO-3G')]
rerunh2n = h2n_params[(h2n_params['2n']>=18)]

# Set to True to only (re)generate post-processing jobs for the big acenes
# (dodecacene/undecacene/henicosacene/icosacene). Set to False to also sweep
# every H2n hydrogen chain (H18-H50, all basis sets) each time this is run.
acenes_only = True
rerundf = rerunacene if acenes_only else pd.concat([rerunh2n,rerunacene])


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

n_shots = 80_000
# n_shots = None
if n_shots in (10_000_000, 80_000):
    shot_ext = f"{{n_shots}}_"
else:
    shot_ext = ""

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
<<<<<<< HEAD
    suffix = 'dLUCJ'
else:
    pattern = 'heavyhex'
    suffix = 'LUCJ'

# Detect which backend actually produced the hardware counts at RUN TIME,
# rather than trusting whatever backend was baked in when this post-process
# script was generated -- the counts file may not have existed yet back
# then (e.g. the hardware job was still queued/running).
counts_glob = os.path.join(name_basis_layer_path, f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_*_{{suffix}}_counts.npz")
matches = sorted(glob(counts_glob))
if matches:
    counts = matches[0]
    backend_name = os.path.basename(counts).split("_real_")[1].split(f"_{{suffix}}_")[0]
else:
    backend_name = {backend_name!r}
    counts = os.path.join(name_basis_layer_path, f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{suffix}}_counts.npz")
    print(f"WARNING: no counts file found matching '{{counts_glob}}'; defaulting backend_name to {{backend_name!r}}")

FCIDUMP = os.path.join(name_basis_layer_path, f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{suffix}}_FCIDUMP")
save_energy = os.path.join(name_basis_layer_path, f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{suffix}}_energy_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches.txt")
save_SCI = os.path.join(name_basis_layer_path, f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{suffix}}_SCI_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches")
=======
    counts = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_dLUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_dLUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_dLUCJ_energy_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_dLUCJ_SCI_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches")
else:
    pattern = 'heavyhex'
    counts = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_LUCJ_counts.npz")
    FCIDUMP = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_LUCJ_FCIDUMP")
    save_energy = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_LUCJ_energy_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches.txt")
    save_SCI = os.path.join(name_basis_layer_path,f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_LUCJ_SCI_{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches")
>>>>>>> 83c3c18f (Fix postprocess rerun generator: detect backend from counts file)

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
                shots=n_shots, 
                optimization_level=3, 
                channel='ibm_quantum_platform',
                instance="***REMOVED-INSTANCE***",
                distributed=distributed, 
<<<<<<< HEAD
                backend_name=backend_name, 
=======
                backend_name={backend!r}, 
>>>>>>> 83c3c18f (Fix postprocess rerun generator: detect backend from counts file)
                samples_per_batch={samples_per_batch},
                max_iterations={max_iterations},
                num_batches={num_batches},
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                verbose=True)

print(name, basis, distributed, layers)
if os.path.exists(counts) is True:
    finalE, subspace_dimension = initlucj(runjobs=False,postprocess=True,bitarraypath=counts,usefulqrum=True)
    with open(save_energy, 'w') as f:
        for i in name, basis, distributed, layers,subspace_dimension, finalE:
            f.writelines(f"{{i}}\\n")
else:
    raise FileNotFoundError(f"Missing counts file: {{counts}}")"""




slurm_template_nibi = """\
#!/bin/bash
#SBATCH --time=5-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="{job_id}"
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task={n_jobs}
#SBATCH --mem-per-cpu=15GB
#SBATCH --error={input_name}.e%J
#SBATCH --output={input_name}.o%J

set -e

echo 'About to run python file'
module load python/3.11
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

echo "TEMP DIR: $SLURM_TMPDIR"
source /home/gjones/scratch/tmp_env/bin/activate
# virtualenv --no-download $SLURM_TMPDIR/env
# source $SLURM_TMPDIR/env/bin/activate
# pip install --no-index --upgrade pip
# pip install --find-links=/home/gjones/projects/def-jacobsen/gjones/wheels/ fulqrum
# pip install -e /home/gjones/scratch/distributed_LUCJ/
# pip install openfermion

export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS={n_jobs}
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_MAX_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
python {input_name}.py
rm -rf $SLURM_TMPDIR
echo "File run complete."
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


# hostname = socket.gethostname()
hostname = 'nibi'


# In[ ]:


# samples_per_batch = [1000,2000,5000,20000]
samples_per_batch = 20000
max_iterations = 10
num_batches = [10,15,20]


# In[ ]:


# n_shots = 10_000_000
n_shots = 80_000
# n_shots = None
if n_shots in (10_000_000, 80_000):
    shot_ext = f"{n_shots}_"
else:
    shot_ext = ""


# In[ ]:


# Backends in order of preference: use pittsburgh counts when they exist, otherwise fall back to quebec.
BACKENDS = ['ibm_pittsburgh', 'ibm_quebec']
device = 'real'

# Non-distributed (LUCJ) postprocessing is only wanted for these (name, basis); everything else is dLUCJ only.
LUCJ_RUNS = {('undecacene', 'STO-3G'), ('H26', 'cc-pVDZ'), ('H26', 'cc-pVTZ'), ('H26', 'STO-3G')}

# If a quebec energy file already exists for a config, still redo it with pittsburgh counts?
REDO_IF_QUEBEC_ENERGY_EXISTS = True


def stem(name, basis, layers, backend, method):
    return f"{shot_ext}{name}_{basis}_L{layers}_{device}_{backend}_{method}"


manifest = []
for _, row in rerundf.iterrows():
    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    name = os.path.basename(structure).replace(".xyz","")
<<<<<<< HEAD
    layers = 1
    device = 'real'

    name_basis_path = os.path.join(name, basis)
    name_basis_layer_path = os.path.join(name_basis_path, f"L{layers}")
    # icosacene/henicosacene can't fit on the Heron (heavy-hex) coupling map,
    # so only dLUCJ (all-to-all) applies to them. dodecacene/undecacene can
    # run both, and undecacene's LUCJ track still needs postprocessing.
    heron_incompatible = {'henicosacene', 'icosacene'}
    distributed_values = [True] if name in heron_incompatible else [False, True]
    for distributed, layers in product(distributed_values,[1]):
        suffix = "dLUCJ" if distributed else "LUCJ"

        # Auto-detect which backend actually produced the hardware counts for
        # this molecule instead of assuming a single fixed device. Big acenes
        # like icosacene/henicosacene were run on a different backend than
        # smaller molecules, so look up the real device extension from the
        # counts file on disk rather than hardcoding it.
        counts_glob = os.path.join(name_basis_layer_path, f"{shot_ext}{name}_{basis}_L{layers}_real_*_{suffix}_counts.npz")
        matches = sorted(glob(counts_glob))
        if matches:
            backend_name = os.path.basename(matches[0]).split("_real_")[1].split(f"_{suffix}_")[0]
        else:
            backend_name = 'ibm_quebec'
            print(f"WARNING: no counts file found matching '{counts_glob}'; "
                  f"defaulting backend_name to {backend_name!r} for {name}/{basis}/L{layers} ({suffix})")

        for numbatches in num_batches:       
            if distributed:
                general_name = f"{shot_ext}{name}_{basis}_L{layers}_{device}_{backend_name}_dLUCJ_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches"
                save_energy = os.path.join(name_basis_layer_path, f"{shot_ext}{name}_{basis}_L{layers}_real_{backend_name}_dLUCJ_energy_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches.txt")
                job_id = general_name
            else:
                general_name = f"{shot_ext}{name}_{basis}_L{layers}_{device}_{backend_name}_LUCJ_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches"
                save_energy = os.path.join(name_basis_layer_path, f"{shot_ext}{name}_{basis}_L{layers}_real_{backend_name}_LUCJ_energy_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches.txt")
                job_id = general_name
=======

    name_basis_layer_path = None
    modes = [True, False] if (name, basis) in LUCJ_RUNS else [True]
    for distributed, layers in product(modes, [1]):
        method = 'dLUCJ' if distributed else 'LUCJ'
        name_basis_layer_path = os.path.join(name, basis, f"L{layers}")

        # pick the backend whose counts file actually exists
        backend = next((b for b in BACKENDS
                        if os.path.exists(os.path.join(name_basis_layer_path, stem(name, basis, layers, b, method) + "_counts.npz"))), None)
        if backend is None:
            print(f"SKIP (no counts for any backend): {name} {basis} {method}")
            continue
>>>>>>> 83c3c18f (Fix postprocess rerun generator: detect backend from counts file)

        for numbatches in num_batches:
            general_name = f"{stem(name, basis, layers, backend, method)}_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches"
            energy_name = lambda b: os.path.join(name_basis_layer_path, f"{stem(name, basis, layers, b, method)}_energy_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches.txt")

            if os.path.exists(energy_name(backend)):
                print(f"SKIP (energy exists): {energy_name(backend)}")
                continue
            if not REDO_IF_QUEBEC_ENERGY_EXISTS and os.path.exists(energy_name('ibm_quebec')):
                print(f"SKIP (quebec energy exists): {energy_name('ibm_quebec')}")
                continue

            print(f"{backend:15s} {general_name}")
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
                    layers=layers,
                    backend=backend,
                    samples_per_batch=samples_per_batch,
                    max_iterations=max_iterations,
                    num_batches=numbatches,
                    backend_name=backend_name,
                ))

            with open(f"{general_name}_run.sh", "w") as f:
                f.write(slurm_template_nibi.format(
                    job_id=general_name,
                    input_name=f"{general_name}_post_process",
                    n_jobs=64
                ))

            os.chmod(f"{general_name}_run.sh", 0o755)
            manifest.append(f"{general_name}_run.sh")

with open("rerun_manifest.txt", "w") as f:
    f.write("\n".join(manifest) + "\n")
print(f"\n{len(manifest)} jobs written to rerun_manifest.txt")
