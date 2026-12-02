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
from dlucj.sqd_inputs import counts_file, result_tag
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
# Can also be set from the environment, e.g.  ACENES_ONLY=1 N_SHOTS=1000000 python postprocess_fulqrum_cluster.py
acenes_only = os.environ.get("ACENES_ONLY", "0") == "1"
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

n_shots = {n_shots}
if n_shots is not None:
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
from dlucj.sqd_inputs import counts_file, fcidump_file, result_tag
method = 'dLUCJ' if distributed else 'LUCJ'
pattern = 'alltoall' if distributed else 'heavyhex'
run_stem = os.path.join(name_basis_layer_path, f"{{shot_ext}}{{name}}_{{basis}}_L{{layers}}_real_{backend}_{{method}}")
tag = result_tag(distributed and os.environ.get("RANDOM_CONTROL") != "1", {negative_weights!r})
suffix = f"{samples_per_batch}spb_{max_iterations}maxiter_{num_batches}batches"
if os.environ.get("RANDOM_CONTROL") == "1":
    counts = run_stem + "_counts.npz"          # only used to name the synthetic RANDOM counts below
else:
    counts = counts_file(run_stem, distributed)   # signed counts for dLUCJ (QPD sign + alpha/beta order)
fcidump = fcidump_file(run_stem)               # Hamiltonian saved with the hardware run
save_energy = f"{{run_stem}}_{{tag}}_energy_{{suffix}}.json"
save_SCI = f"{{run_stem}}_{{tag}}_SCI_{{suffix}}"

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
                layers=layers,
                device='real',
                shots=n_shots, 
                optimization_level=3, 
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed, 
                backend_name={backend!r}, 
                samples_per_batch={samples_per_batch},
                max_iterations={max_iterations},
                num_batches={num_batches},
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                negative_weights={negative_weights!r},
                sqd_seed={sqd_seed},
                verbose=True)

if os.environ.get("RANDOM_CONTROL") == "1":
    from qiskit_addon_sqd.counts import generate_counts_bipartite_hamming, counts_to_arrays
    random_counts = counts.replace("_counts.npz", "_RANDOM_counts.npz")
    if not os.path.exists(random_counts):
        n_qubits = 2 * len(active_space)
        # num_elec_a/num_elec_b are only set inside Initialize(), which __init__ does not call --
        # run it explicitly first (with bitarraypath already set so the CCSD-skip gate applies,
        # same cost as the real postprocess call that follows).
        initlucj.bitarraypath = counts
        initlucj.fcidump_file = fcidump
        initlucj.Initialize()
        cd = generate_counts_bipartite_hamming(
            n_shots, n_qubits,
            hamming_right=initlucj.num_elec_a, hamming_left=initlucj.num_elec_b,
            rand_seed=int(os.environ.get("RANDOM_CONTROL_SEED", 0)),
        )
        bm, pa = counts_to_arrays(cd)
        np.savez(random_counts, bitstring_matrix_full=bm, probs_arr_full=pa)
    counts = random_counts
    save_energy = save_energy.replace(f"_{{tag}}_energy_", f"_RANDOM_{{tag}}_energy_")
    save_SCI = save_SCI.replace(f"_{{tag}}_SCI_", f"_RANDOM_{{tag}}_SCI_")

print(name, basis, distributed, layers)
if not os.path.exists(counts):
    raise FileNotFoundError(f"Missing counts file: {{counts}}")
initlucj(runjobs=False, postprocess=True, bitarraypath=counts, fcidump_file=fcidump, usefulqrum=True)
result = dict(
    name=name, basis=basis, backend={backend!r}, method=method, layers=layers, n_shots=n_shots,
    samples_per_batch={samples_per_batch}, max_iterations={max_iterations}, num_batches={num_batches},
    final_energy=initlucj.total_energy, min_energy=initlucj.min_energy,
    mean_energy=initlucj.mean_energy, std_energy=initlucj.std_energy,
    final_subspace_dimension=initlucj.subspace_dimension,
    min_subspace_dimension=initlucj.min_subspace_dimension,
    max_subspace_dimension=initlucj.max_subspace_dimension,
    counts_file=counts, fcidump_file=fcidump,
    negative_weights={negative_weights!r} if distributed else None, sqd_seed={sqd_seed},
)
if initlucj.sci_state is not None:
    initlucj.sci_state.save(save_SCI)
with open(save_energy, 'w') as f:
    json.dump(result, f, indent=2)
print(result)"""




slurm_template_nibi = """\
#!/bin/bash
#SBATCH --time=5-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --job-name="{job_id}"
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task={n_jobs}
#SBATCH --mem-per-cpu={mem_per_cpu}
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
# Subspace size per batch; the actual CI subspace dimension is samples_per_batch**2 (every alpha
# half-string pairs with every beta half-string, see fulqum_sqd.py's `half_strs`), so memory scales
# QUADRATICALLY with this -- e.g. SAMPLES_PER_BATCH=100000 python postprocess_fulqrum_cluster.py for
# a calibration run, before committing to a large production value.
samples_per_batch = int(os.environ.get("SAMPLES_PER_BATCH", 20000))
max_iterations = 10
# Batch-count sweep, e.g. NUM_BATCHES=25,30 python postprocess_fulqrum_cluster.py to extend past the
# default sweep without regenerating/duplicating the already-submitted K=10,15,20 jobs.
num_batches = [int(k) for k in os.environ["NUM_BATCHES"].split(",")] if os.environ.get("NUM_BATCHES") else [10,15,20]


# In[ ]:


# Shot count of the counts files to post-process, e.g.  N_SHOTS=2250000 python postprocess_fulqrum_cluster.py
n_shots = int(os.environ.get("N_SHOTS", 80_000))
# n_shots = None
if n_shots is not None:
    shot_ext = f"{n_shots}_"
else:
    shot_ext = ""


# In[ ]:


# The ibm_quebec dLUCJ runs used incorrectly scaled shot counts, so dLUCJ postprocessing uses ibm_pittsburgh only.
# Non-distributed LUCJ runs are valid on ibm_quebec (there are none for the largest systems), so LUCJ uses ibm_quebec only.
BACKEND = {'dLUCJ': 'ibm_pittsburgh', 'LUCJ': 'ibm_quebec'}
# ibm_aachen dLUCJ counts (second backend for the larger-shot runs) are post-processed too; they are only compared in HCIAnalysis section 4.
BACKENDS = [('dLUCJ', 'ibm_pittsburgh'), ('dLUCJ', 'ibm_aachen'), ('LUCJ', 'ibm_quebec')]
# Exception: these systems have no 80k ibm_quebec LUCJ run, so their ibm_pittsburgh LUCJ counts are used instead.
# H34/H42/H50/dodecacene/icosacene added 2026-10-13: their 1,000,000-shot LUCJ reruns (replacing retired
# ibm_quebec baselines, see the Sieglinde IBM Quantum Credits batch) are on ibm_pittsburgh only.
LUCJ_PITTSBURGH = {'H10', 'H18', 'undecacene', 'H34', 'H42', 'H50', 'dodecacene', 'icosacene'}
device = 'real'

# Restrict to specific systems, e.g.  ONLY=H18,undecacene python postprocess_fulqrum_cluster.py
only = {s for s in os.environ.get("ONLY", "").split(",") if s}

# 2026-12-01: dLUCJ jobs read the signed counts and every job the saved FCIDUMP, with a fixed SQD seed,
# and write <run>_v3[_<mode>]_energy_*.json (never the old _energy_*.txt names, so no result is overwritten).
# NEGATIVE_WEIGHTS = clip | nearest | abs (dlucj.generallucj.quasi_to_probabilities).
NEGATIVE_WEIGHTS = os.environ.get("NEGATIVE_WEIGHTS", "clip")
SQD_SEED = int(os.environ.get("SQD_SEED", 12345))


def stem(name, basis, layers, backend, method):
    return f"{shot_ext}{name}_{basis}_L{layers}_{device}_{backend}_{method}"


# seff showed CPU/memory use scales with active-space size, not with the flat 64 cores / 15GB-per-core
# every job used to request regardless of system: H34-class (68 qubits) used ~42-45% of 64 cores and
# 177-247GB; henicosacene-class (172 qubits) used only ~3-4% of 64 cores (fulqum_sqd's batch loop is
# serial Python with no n_jobs/MPI hook -- the only parallelism is BLAS threading inside each batch's
# diagonalization, which scales much worse once the per-batch CI matrix gets this large) but 422-507GB.
# Tiered by qubit count (threshold picked to separate the two measured regimes) so neither class pays
# for idle cores (small systems) or runs out of memory headroom for a deeper batch sweep (large systems).
def resource_tier(active_space):
    n_qubits = 2 * len(active_space)
    if n_qubits > 120:
        return {"cpus": 8, "mem_per_cpu": "85GB"}
    return {"cpus": 32, "mem_per_cpu": "18GB"}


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
    if only and name not in only:
        continue

    backends = BACKENDS + [('LUCJ', 'ibm_pittsburgh')] if name in LUCJ_PITTSBURGH else BACKENDS
    name_basis_layer_path = None
    for (method, backend), layers in product(backends, [1]):
        distributed = method == 'dLUCJ'
        name_basis_layer_path = os.path.join(name, basis, f"L{layers}")

        run_stem = os.path.join(name_basis_layer_path, stem(name, basis, layers, backend, method))
        try:
            counts_file(run_stem, distributed)     # signed counts for dLUCJ
        except FileNotFoundError as e:
            print(f"SKIP ({e})")
            continue
        tag = result_tag(distributed and os.environ.get("RANDOM_CONTROL") != "1", NEGATIVE_WEIGHTS)

        for numbatches in num_batches:
            random_control = os.environ.get("RANDOM_CONTROL") == "1"
            general_name = f"{tag}_{stem(name, basis, layers, backend, method)}_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches"
            energy_file = f"{run_stem}_{tag}_energy_{samples_per_batch}spb_{max_iterations}maxiter_{numbatches}batches.json"
            if random_control:
                general_name = f"RANDOM_{general_name}"
                energy_file = energy_file.replace(f"_{tag}_energy_", f"_RANDOM_{tag}_energy_")

            if os.path.exists(energy_file):
                print(f"SKIP (energy exists): {energy_file}")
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
                    n_shots=n_shots,
                    negative_weights=NEGATIVE_WEIGHTS,
                    sqd_seed=SQD_SEED,
                ))

            tier = resource_tier(active_space)
            with open(f"{general_name}_run.sh", "w") as f:
                f.write(slurm_template_nibi.format(
                    job_id=general_name,
                    input_name=f"{general_name}_post_process",
                    n_jobs=tier["cpus"],
                    mem_per_cpu=tier["mem_per_cpu"],
                ))

            os.chmod(f"{general_name}_run.sh", 0o755)
            manifest.append(f"{general_name}_run.sh")

with open("rerun_manifest.txt", "w") as f:
    f.write("\n".join(manifest) + "\n")
print(f"\n{len(manifest)} jobs written to rerun_manifest.txt")
