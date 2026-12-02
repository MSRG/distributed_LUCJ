#!/usr/bin/env python
"""Regenerate the diatomic 3-solver (PySCF/Dice/Fulqrum) postprocessing with the best-of-K fix
(and since 2026-12-01 with the signed dLUCJ counts, saved FCIDUMP and fixed seed, as *_v3* files).

Why this exists: the existing `*_energy_10000spb_10maxiter_15batches_{pyscf,dice,fulqrum}.txt`
files (560 combos x 3 solvers) were all generated before the best-of-K fix -- PySCF/Dice took
`out[-1][-1]` (last batch of the last iteration, not the best) and Fulqrum predates the
dlucj/fulqum_sqd.py e6d88a0d fix (file timestamps are Sep 3; the fix landed Oct 22). No SCI
subspace states were ever saved for these runs either.

This writes ONE combined job per (molecule, basis, layer, method) combo -- not one per solver --
since all three solvers postprocess the SAME existing counts.npz/FCIDUMP (no new hardware shots):
building the LUCJ object's classical chemistry setup (HF/CASCI) once per job and running PySCF,
then Dice, then Fulqrum sequentially inside it avoids 3x the SLURM queue/startup overhead. Output
filenames/layout are byte-for-byte compatible with the existing readers (diatomic_control.py,
diatomic_solvers.py, FindNewRuns.ipynb) so those just need to be rerun once the new files land --
no changes needed there. New this time: each solver's actual SCI/CI state is also saved
(`*_SCI_..._{solver}.npz`), including Fulqrum's via the new FulqrumCIState (see fulqum_sqd.py).

Usage (run from experiments/, same directory as updated_diatomics_parameters.xlsx):
    python diatomic_solvers_rerun.py            # writes job scripts + manifest for every combo
                                                 # whose counts.npz already exists on this machine
    ONLY=BB,BeO python diatomic_solvers_rerun.py   # restrict to specific molecule names

This script only WRITES per-job .py/.sh files and a manifest (diatomic_solvers_manifest.txt); it
never calls sbatch. Submit from the manifest only after explicit approval (see
nibi-job-submission-approval memory -- never sbatch without explicit preapproval, even small jobs).
"""
import os
import sys

import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)

sys.path.insert(0, os.path.dirname(BASE))
from dlucj.sqd_inputs import counts_file  # noqa: E402

# 2026-12-01: dLUCJ reads the signed counts, every job the saved FCIDUMP, with a fixed seed; results are
# written as *_v3[_<mode>]_energy_..._{solver}.txt next to (never over) the old files. Only dLUCJ changes,
# so METHODS defaults to dLUCJ. SOLVERS=pyscf (env, read by each job) skips Dice/Fulqrum, e.g. on a laptop.
NEGATIVE_WEIGHTS = os.environ.get("NEGATIVE_WEIGHTS", "clip")
SQD_SEED = int(os.environ.get("SQD_SEED", 12345))
METHODS = set(os.environ.get("METHODS", "dLUCJ").split(","))

N_DICE_JOBS = 8  # mpirun ranks for the Dice solver; must match --ntasks-per-node below

input_template = """\
import os
import numpy as np
from dlucj.generallucj import LUCJ

structure = {structure!r}
basis = {basis!r}
active_space = {active_space}
sym = {sym!r}
spin_sq = {spin_sq}
charge = {charge}
n_froz = {n_froz}
distributed = {distributed}
layers = {layers}
name = {name!r}

n_dice_jobs = int(os.environ.get("SLURM_NTASKS", {n_dice_jobs}))

name_basis_layer_path = os.path.join(name, basis, f"L{{layers}}")

from dlucj.sqd_inputs import counts_file, fcidump_file, result_tag

if distributed:
    pattern = 'alltoall'
    backend_name = 'ibm_aachen'
    method = 'dLUCJ'
    # dLUCJ files carry a "10000_" shot-count prefix; LUCJ's do not (legacy naming asymmetry).
    run_stem = os.path.join(name_basis_layer_path, f"10000_{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{method}}")
else:
    pattern = 'heavyhex'
    backend_name = 'ibm_quebec'
    method = 'LUCJ'
    run_stem = os.path.join(name_basis_layer_path, f"{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{method}}")

# signed counts for dLUCJ (QPD sign + alpha/beta order, 2026-12-01); the FCIDUMP saved with the run
counts = counts_file(run_stem, distributed)
fcidump = fcidump_file(run_stem)
solvers = os.environ.get("SOLVERS", "pyscf,dice,fulqrum").split(",")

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
                shots=10_000,
                optimization_level=3,
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed,
                backend_name=backend_name,
                samples_per_batch=10000,
                max_iterations=10,
                num_batches=15,
                max_cycle=200,
                save_molden=False,
                n_jobs=1,
                negative_weights={negative_weights!r},
                sqd_seed={sqd_seed},
                verbose=True)

stem = os.path.join(name_basis_layer_path, f"10000_{{name}}_{{basis}}_L{{layers}}_real_{{backend_name}}_{{method}}")


def write_result(solver, finalE, subspace_dimension, sci_state):
    # only Fulqrum samples with the weights; PySCF/Dice use the strings alone
    tag = result_tag(distributed, {negative_weights!r} if solver == "fulqrum" else None)
    save_energy = stem + f"_{{tag}}_energy_10000spb_10maxiter_15batches_{{solver}}.txt"
    save_SCI = stem + f"_{{tag}}_SCI_10000spb_10maxiter_15batches_{{solver}}"
    sci_state.save(save_SCI)
    with open(save_energy, 'w') as f:
        for i in name, basis, distributed, layers, subspace_dimension, finalE:
            f.writelines(f"{{i}}\\n")
    print(f"wrote {{save_energy}}")


print(name, basis, distributed, layers)

for solver in solvers:
    if solver == "fulqrum":
        initlucj(runjobs=False, postprocess=True, bitarraypath=counts, fcidump_file=fcidump, usefulqrum=True)
        write_result("fulqrum", initlucj.total_energy, initlucj.subspace_dimension, initlucj.sci_state)
        continue
    initlucj.n_jobs = 1 if solver == "pyscf" else n_dice_jobs
    out, _ = initlucj(runjobs=False, postprocess=True, bitarraypath=counts, fcidump_file=fcidump)
    best = min(out[-1], key=lambda r: r.energy)
    write_result(solver, initlucj.nuclear_repulsion_energy + best.energy,
                 best.sci_state.ci_strs_a.size * best.sci_state.ci_strs_b.size, best.sci_state)
"""

slurm_template_fir = """\
#!/bin/bash
#SBATCH --time=3:00:00
#SBATCH --account=def-jacobsen_cpu
#SBATCH --job-name="{job_id!r}"
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={n_dice_jobs}
#SBATCH --mem-per-cpu=4GB
#SBATCH --error={input_name}.e%J
#SBATCH --output={input_name}.o%J

module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source ~/scratch/env_distributed_LUCJ/bin/activate

export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

source ~/.ibm_quantum_env

echo "Running {input_name}.py"
python {input_name}.py
echo "Done."
"""


def main():
    params = pd.read_excel("updated_diatomics_parameters.xlsx", index_col=0)
    only = os.environ.get("ONLY")
    if only:
        wanted = set(only.split(","))
        params = params[params["name"].isin(wanted)]

    manifest = []
    n_written, n_skipped = 0, 0
    for _, row in params.iterrows():
        name = row["name"]
        basis = row["basis"]
        for layers in (1, 3):
            for distributed in (False, True):
                backend_name = "ibm_aachen" if distributed else "ibm_quebec"
                method = "dLUCJ" if distributed else "LUCJ"
                name_basis_layer_path = os.path.join(name, basis, f"L{layers}")
                if method not in METHODS:
                    continue
                prefix = "10000_" if distributed else ""
                try:
                    counts_file(os.path.join(name_basis_layer_path,
                                             f"{prefix}{name}_{basis}_L{layers}_real_{backend_name}_{method}"),
                                distributed)
                except FileNotFoundError:
                    n_skipped += 1
                    continue

                general_name = f"v3_10000_{name}_{basis}_L{layers}_real_{backend_name}_{method}_allsolvers"
                job_id = f"diasolv/{basis}/{name}/{method}"

                with open(f"{general_name}_post_process.py", "w") as f:
                    f.write(input_template.format(
                        structure=row["structure"],
                        basis=basis,
                        active_space=row["active_space"],
                        sym=row["sym"],
                        spin_sq=row["spin_sq"],
                        charge=row["charge"],
                        n_froz=row["n_froz"],
                        distributed=distributed,
                        layers=layers,
                        name=name,
                        n_dice_jobs=N_DICE_JOBS,
                        negative_weights=NEGATIVE_WEIGHTS,
                        sqd_seed=SQD_SEED,
                    ))

                run_sh = f"{general_name}_run.sh"
                with open(run_sh, "w") as f:
                    f.write(slurm_template_fir.format(
                        job_id=job_id,
                        input_name=f"{general_name}_post_process",
                        n_dice_jobs=N_DICE_JOBS,
                    ))
                os.chmod(run_sh, 0o755)

                manifest.append(run_sh)
                n_written += 1

    with open("diatomic_solvers_manifest.txt", "w") as f:
        f.write("\n".join(manifest) + "\n")

    print(f"wrote {n_written} job scripts, skipped {n_skipped} combos with no counts.npz")
    print("manifest: diatomic_solvers_manifest.txt (not submitted -- needs explicit sbatch approval)")


if __name__ == "__main__":
    main()
