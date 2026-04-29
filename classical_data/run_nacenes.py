import os
import pandas as pd
from tqdm import tqdm

# Load parameters
nacenes_params = pd.read_excel("../experiments/nacenes_parameters.xlsx", index_col=0)
nacenes_params = nacenes_params[(nacenes_params['structure'].str.contains('undecacene|dodecacene', case=False))&(nacenes_params['basis']=='STO-3G')]
# Root directory for generated jobs
root = "nacenes"

# -------------------------------------------------------------------------
# Templates
# -------------------------------------------------------------------------

input_template = """\
import os
import pandas as pd
from dlucj.classical import run_dice_addon

structure = {structure!r}
basis = {basis!r}
active_space = {active_space!r}
sym = {sym!r}
spin_sq = {spin_sq}
charge = {charge}
n_froz = {n_froz}

n_jobs = {n_jobs}

if n_jobs is None:
    # Use the SLURM-allocated number of tasks
    n_jobs = os.environ.get("SLURM_NTASKS")

out_csv = "Energy.csv"


df = run_dice_addon(structure, basis, active_space, sym, spin_sq, charge, n_froz,n_jobs)
df.to_csv(out_csv, index=False)
print("Done writing Energy.csv")
"""

slurm_template = """\
#!/bin/bash
#SBATCH --time=1-0:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --mem-per-cpu=5GB
#SBATCH --job-name="{job_id}"
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J
echo 'About to run python file'
module load python/3.10

module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

echo "TEMP DIR: $SLURM_TMPDIR"
virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip
pip install -e /home/gjones/projects/def-jacobsen/gjones/qiskit-addon-dice-solver/
pip install -e /home/gjones/scratch/distributed_LUCJ/


export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python input.py

echo "File run complete for $NAME."
"""

# -------------------------------------------------------------------------
# Directory and file generation
# -------------------------------------------------------------------------

os.makedirs(root, exist_ok=True)

for _, row in tqdm(nacenes_params.iterrows(), total=len(nacenes_params)):

    rowdata = row.to_dict()

    # Compute correct relative structure path
    #
    # You are generating:
    #   nacenes/<basis>/<chain>/input.py
    #
    # From this directory to reach:
    #   ../experiments/molecules/n_acenes/H.xyz
    #
    # We need:
    #   ../../../../experiments/molecules/n_acenes/HX.xyz
    #
    structure_rel = os.path.join(
        "../../../../experiments",
        rowdata["structure"]
    )

    basis = str(rowdata["basis"])
    sym = str(rowdata["sym"])
    spin_sq = int(rowdata["spin_sq"])
    charge = int(rowdata["charge"])
    n_froz = int(rowdata["n_froz"])
    active_space = eval(rowdata["active_space"])

    # Example: "H10"
    name = os.path.basename(rowdata["structure"]).replace(".xyz", "")

    # Directory to create
    job_dir = os.path.join(root, basis, name)
    os.makedirs(job_dir, exist_ok=True)

    # Write input.py
    with open(os.path.join(job_dir, "input.py"), "w") as f:
        f.write(input_template.format(
            structure=structure_rel,
            basis=basis,
            active_space=active_space,
            sym=sym,
            spin_sq=spin_sq,
            charge=charge,
            n_froz=n_froz,
            n_jobs=None
        ))

    # Write run.sh
    with open(os.path.join(job_dir, "run.sh"), "w") as f:
        f.write(slurm_template.format(
            job_id=f"HCI/{basis}/{name}"
        ))

    # Make run.sh executable
    os.chmod(os.path.join(job_dir, "run.sh"), 0o755)

print("All job directories created successfully.")
