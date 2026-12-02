import os, json
from dlucj.generallucj import LUCJ, recombine_qpd_subexperiments  # noqa: F401 -- fails on pre-12-01 dlucj

structure = './molecules/n_acenes/henicosacene.xyz'
basis = 'STO-3G'
active_space = range(238, 324)
sym = 'D2h'
spin_sq = 0
charge = 0
n_froz = 238
distributed = True
layers = 1
pattern = 'alltoall' if distributed else 'heavyhex'
n_jobs = os.environ.get("SLURM_NTASKS")

counts = 'henicosacene/STO-3G/L1/1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_signed_counts.npz'
fcidump = 'henicosacene/STO-3G/L1/1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_FCIDUMP'
old_energy_file = 'henicosacene/STO-3G/L1/1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_energy_20000spb_10maxiter_10batches.txt'
new_energy_file = 'henicosacene/STO-3G/L1/1000000_henicosacene_STO-3G_L1_real_ibm_pittsburgh_dLUCJ_v3_abs_energy_20000spb_10maxiter_10batches.json'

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
                layers=layers,
                device='real',
                shots=1000000,
                optimization_level=3,
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed,
                backend_name='ibm_pittsburgh',
                samples_per_batch=20000,
                max_iterations=10,
                num_batches=10,
                max_cycle=200,
                save_molden=False,
                n_jobs=n_jobs,
                negative_weights='abs',
                sqd_seed=12345,
                verbose=True)

initlucj(runjobs=False, postprocess=True, bitarraypath=counts, fcidump_file=fcidump, usefulqrum=True)

old_final_energy = None
if os.path.exists(old_energy_file):
    with open(old_energy_file) as f:
        lines = [l.strip() for l in f.readlines()]
    if len(lines) >= 6:
        old_final_energy = float(lines[5].strip("[]"))

result = dict(
    name='henicosacene', basis=basis, backend='ibm_pittsburgh', method='dLUCJ', layers=layers,
    n_shots=1000000, samples_per_batch=20000, max_iterations=10,
    num_batches=10,
    final_energy=initlucj.total_energy,
    min_energy=initlucj.min_energy,
    mean_energy=initlucj.mean_energy,
    std_energy=initlucj.std_energy,
    final_subspace_dimension=initlucj.subspace_dimension,
    min_subspace_dimension=initlucj.min_subspace_dimension,
    max_subspace_dimension=initlucj.max_subspace_dimension,
    old_energy_file=old_energy_file,
    old_final_energy=old_final_energy,
    counts_file=counts,
    fcidump_file=fcidump,
    negative_weights='abs' if distributed else None,
    sqd_seed=12345,
)
with open(new_energy_file, 'w') as f:
    json.dump(result, f, indent=2)
print(result)
