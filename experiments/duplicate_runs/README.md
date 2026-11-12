# Duplicate post-processing runs

The v2 Fulqrum SQD post-processing is not seeded (`dlucj/fulqum_sqd.py` creates `np.random.default_rng()` without a seed),
so the same run (system, basis, shots, backend, method, samples per batch, iterations, batches) post-processed on two
clusters gives different energies. When the cluster copies were synced on 2026-11-12, both copies of every such run
were saved here, and the canonical file in `<system>/<basis>/L1/` was set to the copy with the lower `min_energy`.

`index.csv` lists each run, both copies and which one was kept. Nothing in the analysis pipeline reads this folder.
