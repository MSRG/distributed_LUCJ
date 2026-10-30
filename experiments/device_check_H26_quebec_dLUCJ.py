import os, json
from dlucj.generallucj import LUCJ

structure = 'molecules/hydrogen_chains/H26.xyz'
basis = 'STO-3G'
active_space = range(0, 26)
sym = 'Dooh'
spin_sq = 0
charge = 0
n_froz = 0

counts = 'H26/STO-3G/L1/80000_H26_STO-3G_L1_real_ibm_quebec_dLUCJ_counts.npz'
assert os.path.exists(counts), counts

initlucj = LUCJ(structure, basis, sym, n_froz=n_froz, active_space=active_space,
                n_electrons=None, n_orbitals=None, spin_sq=spin_sq, charge=charge,
                pattern='alltoall', layers=1, device='real', shots=80000,
                optimization_level=3, channel='ibm_quantum_platform',
                instance=os.environ.get('IBM_QUANTUM_INSTANCE'),
                distributed=True, backend_name='ibm_quebec',
                samples_per_batch=20000, max_iterations=10, num_batches=20,
                max_cycle=200, save_molden=False, n_jobs=os.environ.get('SLURM_NTASKS'),
                verbose=True)

initlucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=True)

result = dict(
    name='H26', basis=basis, backend='ibm_quebec', method='dLUCJ',
    final_energy=initlucj.total_energy, min_energy=initlucj.min_energy,
    mean_energy=initlucj.mean_energy, std_energy=initlucj.std_energy,
    final_subspace_dimension=initlucj.subspace_dimension,
    min_subspace_dimension=initlucj.min_subspace_dimension,
    max_subspace_dimension=initlucj.max_subspace_dimension,
)
with open('device_check_H26_quebec_dLUCJ_result.json', 'w') as f:
    json.dump(result, f, indent=2)
print(result)
