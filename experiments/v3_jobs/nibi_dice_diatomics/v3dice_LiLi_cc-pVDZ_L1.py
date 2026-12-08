import os
import numpy as np
from dlucj.generallucj import LUCJ

structure = 'molecules/diatomics/LiLi.xyz'
basis = 'cc-pVDZ'
active_space = range(2,10)
sym = 'c2v'
spin_sq = 0
charge = 0
n_froz = 2
distributed = True
layers = 1
name = 'LiLi'

n_dice_jobs = int(os.environ.get("SLURM_NTASKS", 8))

name_basis_layer_path = os.path.join(name, basis, f"L{layers}")

from dlucj.sqd_inputs import counts_file, fcidump_file, result_tag

if distributed:
    pattern = 'alltoall'
    backend_name = 'ibm_aachen'
    method = 'dLUCJ'
    # dLUCJ files carry a "10000_" shot-count prefix; LUCJ's do not (legacy naming asymmetry).
    run_stem = os.path.join(name_basis_layer_path, f"10000_{name}_{basis}_L{layers}_real_{backend_name}_{method}")
else:
    pattern = 'heavyhex'
    backend_name = 'ibm_quebec'
    method = 'LUCJ'
    run_stem = os.path.join(name_basis_layer_path, f"{name}_{basis}_L{layers}_real_{backend_name}_{method}")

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
                negative_weights='abs',
                sqd_seed=12345,
                verbose=True)

stem = os.path.join(name_basis_layer_path, f"10000_{name}_{basis}_L{layers}_real_{backend_name}_{method}")


def write_result(solver, finalE, subspace_dimension, sci_state):
    # only Fulqrum samples with the weights; PySCF/Dice use the strings alone
    tag = result_tag(distributed, 'abs' if solver == "fulqrum" else None)
    save_energy = stem + f"_{tag}_energy_10000spb_10maxiter_15batches_{solver}.txt"
    save_SCI = stem + f"_{tag}_SCI_10000spb_10maxiter_15batches_{solver}"
    sci_state.save(save_SCI)
    with open(save_energy, 'w') as f:
        for i in name, basis, distributed, layers, subspace_dimension, finalE:
            f.writelines(f"{i}\n")
    print(f"wrote {save_energy}")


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
