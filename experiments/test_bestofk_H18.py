"""Correctness test for the best-of-K fix (e6d88a0d) and the min/final/mean/std cross-iteration
tracking added on top of it in dlucj/fulqum_sqd.py. Reruns H18 STO-3G LUCJ (real 80k-shot counts)
at num_batches=10 and num_batches=1, compares against the pre-fix on-disk K=10 result
(-9.1846549 Ha, last-batch-wins, pre-dating both fixes). Not a production run; writes to
test_bestofk_H18_results.txt, does not touch any real energy file.
"""
from dlucj.generallucj import LUCJ
import os

counts = "H18/STO-3G/L1/80000_H18_STO-3G_L1_real_ibm_pittsburgh_LUCJ_counts.npz"
assert os.path.exists(counts), counts

results = {}
for num_batches in (1, 10):
    lucj = LUCJ(
        "molecules/hydrogen_chains/H18.xyz",
        "STO-3G",
        "Dooh",
        n_froz=0,
        active_space=range(0, 18),
        n_electrons=None,
        n_orbitals=None,
        spin_sq=0,
        charge=0,
        pattern="heavyhex",
        layers=1,
        device="real",
        shots=80_000,
        optimization_level=3,
        channel="ibm_quantum_platform",
        instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
        distributed=False,
        backend_name="ibm_pittsburgh",
        samples_per_batch=20000,
        max_iterations=10,
        num_batches=num_batches,
        max_cycle=200,
        save_molden=False,
        n_jobs=os.environ.get("SLURM_NTASKS"),
        verbose=True,
    )
    lucj(runjobs=False, postprocess=True, bitarraypath=counts, usefulqrum=True)
    results[num_batches] = dict(
        final=lucj.total_energy, min=lucj.min_energy, mean=lucj.mean_energy, std=lucj.std_energy,
        max_subspace_dimension=lucj.max_subspace_dimension,
    )
    print(f"num_batches={num_batches}: {results[num_batches]}")

with open("test_bestofk_H18_results.txt", "w") as f:
    f.write("K=1 (trivial, final/min/mean must all agree -- only one iteration's one batch):\n")
    f.write(f"  {results[1]}\n")
    f.write("K=10 new (final = last iteration's best-of-10; min = best of all iterations/batches; "
            "mean/std across iterations):\n")
    f.write(f"  {results[10]}\n")
    f.write("K=10 old (pre-fix, last-batch-wins AND last-iteration-only, from disk): -9.1846549 Ha\n")
    f.write(f"K=1 final == min == mean ? {results[1]['final'] == results[1]['min'] == results[1]['mean']}\n")
    f.write(f"K=10 min <= K=10 final ? {results[10]['min'] <= results[10]['final']}\n")
    f.write(f"K=10 min <= old last-batch-wins value ? {results[10]['min'] <= -9.1846549}\n")
