import os, json
import numpy as np
from dlucj.generallucj import LUCJ, combine_subsystem_counts  # noqa: F401 -- fails on pre-f6df3020 dlucj

structure = 'molecules/diatomics/BeLi.xyz'
basis = 'cc-pVTZ'
active_space = range(2, 10)
sym = 'c2v'
spin_sq = 1
charge = 0
n_froz = 2
distributed = True
layers = 3
pattern = 'alltoall' if distributed else 'heavyhex'
n_jobs = 1  # PySCF solver (string "1" from SLURM_NTASKS would select Dice)

counts = 'BeLi/cc-pVTZ/L3/10000_BeLi_cc-pVTZ_L3_real_ibm_aachen_dLUCJ_counts.npz'
old_energy_file = 'BeLi/cc-pVTZ/L3/10000_BeLi_cc-pVTZ_L3_real_ibm_aachen_dLUCJ_energy_20000spb_5maxiter_15batches.txt'
new_energy_file = 'BeLi/cc-pVTZ/L3/10000_BeLi_cc-pVTZ_L3_real_ibm_aachen_dLUCJ_v2_pyscf_energy_20000spb_5maxiter_15batches.json'

if not os.path.exists(counts):
    raise FileNotFoundError(f"Missing counts file: {counts}")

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
                shots=10000,
                optimization_level=3,
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed,
                backend_name='ibm_aachen',
                samples_per_batch=20000,
                max_iterations=5,
                num_batches=15,
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                verbose=True)

out, _ = initlucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=False)
# PySCF path returns per-iteration batch results; reduce them the way PostprocessFulqrum reports
_best = [min(it, key=lambda r: r.energy) for it in out]
_E = [float(b.energy + initlucj.nuclear_repulsion_energy) for b in _best]
_D = [int(b.sci_state.ci_strs_a.size * b.sci_state.ci_strs_b.size) for b in _best]
_i = int(np.argmin(_E))
initlucj.total_energy, initlucj.subspace_dimension = _E[-1], _D[-1]
initlucj.min_energy, initlucj.min_subspace_dimension = _E[_i], _D[_i]
initlucj.mean_energy, initlucj.std_energy = float(np.mean(_E)), float(np.std(_E))
initlucj.max_subspace_dimension = max(_D)

old_final_energy = None
if os.path.exists(old_energy_file):
    with open(old_energy_file) as f:
        lines = [l.strip() for l in f.readlines()]
    if len(lines) >= 6:
        old_final_energy = float(lines[5].strip("[]"))

result = dict(
    name='BeLi', basis=basis, backend='ibm_aachen', method='dLUCJ', layers=layers, solver='pyscf',
    n_shots=10000, samples_per_batch=20000, max_iterations=5,
    num_batches=15,
    final_energy=initlucj.total_energy,
    min_energy=initlucj.min_energy,
    mean_energy=initlucj.mean_energy,
    std_energy=initlucj.std_energy,
    final_subspace_dimension=initlucj.subspace_dimension,
    min_subspace_dimension=initlucj.min_subspace_dimension,
    max_subspace_dimension=initlucj.max_subspace_dimension,
    old_energy_file=old_energy_file,
    old_final_energy=old_final_energy,
)
with open(new_energy_file, 'w') as f:
    json.dump(result, f, indent=2)
print(result)
