import os, time, json
from dlucj.generallucj import LUCJ

structure = "molecules/hydrogen_chains/H10.xyz"
basis = "STO-3G"
active_space = range(0, 10)
sym = "Dooh"
spin_sq = 0
charge = 0
n_froz = 0
distributed = False  # LUCJ
layers = 1

counts = "H10/STO-3G/L1/80000_H10_STO-3G_L1_real_ibm_pittsburgh_LUCJ_counts.npz"
old_energy_file = "H10/STO-3G/L1/80000_H10_STO-3G_L1_real_ibm_pittsburgh_LUCJ_energy_10000spb_10maxiter_15batches.txt"

assert os.path.exists(counts), counts

initlucj = LUCJ(structure,
                basis,
                sym,
                n_froz=n_froz,
                active_space=active_space,
                n_electrons=None,
                n_orbitals=None,
                spin_sq=spin_sq,
                charge=charge,
                pattern='heavyhex',
                layers=1,
                device='real',
                shots=80000,
                optimization_level=3,
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=distributed,
                backend_name='ibm_pittsburgh',
                samples_per_batch=10000,
                max_iterations=10,
                num_batches=15,
                max_cycle=200,
                save_molden=False,
                n_jobs=None,
                verbose=True)

t0 = time.time()
initlucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=True)
elapsed = time.time() - t0

with open(old_energy_file) as f:
    old_lines = [l.strip() for l in f.readlines()]
old_final_energy = float(old_lines[5].strip("[]"))

print("\n=== RESULT ===")
print(f"elapsed_seconds={elapsed:.1f}")
print(f"t1={initlucj.t1}  t2={initlucj.t2}  (expect None, None -- CCSD skipped)")
print(f"final_energy={initlucj.total_energy}")
print(f"min_energy={initlucj.min_energy}")
print(f"mean_energy={initlucj.mean_energy}")
print(f"std_energy={initlucj.std_energy}")
print(f"final_subspace_dimension={initlucj.subspace_dimension}")
print(f"min_subspace_dimension={initlucj.min_subspace_dimension}")
print(f"max_subspace_dimension={initlucj.max_subspace_dimension}")
print(f"old_final_energy (buggy code)={old_final_energy}")
