#!/usr/bin/env python3
import os
import pandas as pd
from tqdm import tqdm

# ============================================================
# Load nacene parameters
# ============================================================

param_path = "../experiments/nacenes_parameters.xlsx"
df = pd.read_excel(param_path, index_col=0)

# Generate molecule names
df["name"] = [
    os.path.basename(p).replace(".xyz", "")
    for p in df.structure
]

# Target only undecacene + dodecacene
targets = ["undecacene", "dodecacene"]
df = df[df["name"].isin(targets)]

# All basis sets used in these rows
basis_sets = sorted(df["basis"].unique())

# Base output directory
ROOT = "nacenes"
os.makedirs(ROOT, exist_ok=True)

# ============================================================
# SLURM script template
# ============================================================

slurm_template = """#!/bin/bash
#SBATCH --time=0-4:00:00
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --mem-per-cpu=5000M
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J

if [ -z "$NAME" ]; then
    NAME="unnamed_job"
fi

echo "Job name: $NAME"
scontrol update JobId=$SLURM_JOB_ID JobName="${NAME##*/}"

echo 'About to run python file'
module load python/3.10
module load openmpi
module load symengine rust
module load hdf5
module load openblas
source /lustre09/project/6004825/gjones/ENV/bin/activate
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
echo "Running in directory: $(pwd)"
echo "Using input file: input.py"

python input.py

echo "File run complete for $NAME."
"""

# ============================================================
# Generate directory tree
# ============================================================

print("\n=== Generating N-acene directory tree ===")

for basis in tqdm(basis_sets, desc="Basis sets"):

    basis_dir = os.path.join(ROOT, basis)
    os.makedirs(basis_dir, exist_ok=True)

    subdf = df[df["basis"] == basis]

    for _, row in tqdm(subdf.iterrows(), total=len(subdf), leave=False):

        name = row["name"]
        mol_dir = os.path.join(basis_dir, name)
        os.makedirs(mol_dir, exist_ok=True)

        # Structure path relative to the run folder
        structure_rel = os.path.join(
            "../../../../experiments",
            str(row["structure"])
        )

        # -----------------------------------------------------
        # input.py
        # -----------------------------------------------------
        input_text = f"""from dlucj.classical import run_classical

structure = "{structure_rel}"
basis = "{basis}"
active_space = {row['active_space']}
sym = "{row['sym']}"
spin_sq = {int(row['spin_sq'])}
charge = {int(row['charge'])}
n_froz = {int(row['n_froz'])}

run_classical(structure, basis, active_space, sym, spin_sq, charge, n_froz)
"""

        with open(os.path.join(mol_dir, "input.py"), "w") as f:
            f.write(input_text)

        # -----------------------------------------------------
        # run.sh
        # -----------------------------------------------------
        with open(os.path.join(mol_dir, "run.sh"), "w") as f:
            f.write(slurm_template)

# ============================================================
# submitall.sh (in top-level nacenes directory)
# ============================================================

submitall_path = os.path.join(ROOT, "submitall.sh")
with open(submitall_path, "w") as f:
    f.write("#!/bin/bash\n\nfind . -name run.sh -execdir sbatch {} \\;\n")

print("\nFinished. Tree written to ./nacenes/")
