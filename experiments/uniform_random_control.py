#!/usr/bin/env python
"""Uniform random-bitstring control for SQD (Arno, 2026-11-10, item 2), matched to the hardware samples.

The existing RANDOM control (make_random_control_counts.py / RANDOM_CONTROL=1 in
postprocess_fulqrum_cluster.py) draws only strings with the correct per-spin-sector electron counts
(generate_counts_bipartite_hamming). Hardware samples are ~98% wrong-electron-number strings, and
configuration recovery acts on exactly those, so that control cannot test the recovery pathway.
This control instead uses uniformly random 2*N_MO-bit strings -- the same definition as the
diatomic control (diatomic_control.py::sqd_random) -- so it goes through configuration recovery
just like the hardware data. The valid-only RANDOM control is left untouched.

Definition: n distinct bitstrings drawn uniformly from {0,1}^(2 N_MO), each with weight 1/n, where
n = number of distinct bitstrings in the hardware counts.npz (as for the diatomics). For the large
systems this equals the shot count (e.g. H34 STO-3G LUCJ 8e4: 80,000 distinct of 80,000 shots).

Outputs (never overwrites hardware or RANDOM files):
    {stem}_UNIFORM_counts.npz                                     (next to the hardware counts.npz)
    {stem}_UNIFORM_v2_energy_{spb}spb_{maxiter}maxiter_{K}batches.json  (written by the job)
    {OUTDIR}/<cluster>_<account>/v2_UNIFORM_{stem}_..._{post_process.py,run.sh} + manifest.txt

Jobs reuse the v2 post-processing template, resources and cluster routing from repostprocess_v2.py.
This script only writes files; it does not sbatch (see nibi-job-submission-approval).

    python uniform_random_control.py H34 STO-3G 80000 ibm_quebec LUCJ            # K = 10,15,20
    python uniform_random_control.py H34 STO-3G 80000 ibm_quebec LUCJ --K 10 --seed 1
"""
import argparse
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)

# Pull the definitions (templates, resources(), target(), ENV/LAUNCH, all_params, V2_TAG) from
# repostprocess_v2.py without running its job-generation loop, which starts at `manifest = []`.
_src = open(os.path.join(HERE, "repostprocess_v2.py")).read()
_marker = "\nmanifest = []\n"
assert _marker in _src, "repostprocess_v2.py layout changed: cannot find the start of its main loop"
_v2 = {"__name__": "repostprocess_v2_defs", "__file__": os.path.join(HERE, "repostprocess_v2.py")}
exec(compile(_src.split(_marker)[0], "repostprocess_v2.py", "exec"), _v2)

TAG = "UNIFORM"


def uniform_strings(n, n_qubits, seed):
    """n distinct uniformly random n_qubits-bit strings (fewer only if 2**n_qubits < n)."""
    n = min(n, 2 ** n_qubits) if n_qubits < 63 else n
    rng = np.random.default_rng(seed)
    mat = np.unique(rng.integers(0, 2, size=(n, n_qubits), dtype=bool), axis=0)
    while len(mat) < n:  # top up the rare duplicates
        extra = rng.integers(0, 2, size=(n - len(mat), n_qubits), dtype=bool)
        mat = np.unique(np.vstack([mat, extra]), axis=0)
    return mat[rng.permutation(len(mat))]


def make_counts(hw_counts, seed):
    out = hw_counts.replace("_counts.npz", f"_{TAG}_counts.npz")
    assert out != hw_counts
    hw = np.load(hw_counts)["bitstring_matrix_full"]
    n_qubits = hw.shape[1]
    n = len(np.unique(hw, axis=0))
    if os.path.exists(out):
        print(f"exists, not regenerated: {out}")
        return out, n_qubits, n
    mat = uniform_strings(n, n_qubits, seed)
    np.savez(out, bitstring_matrix_full=mat, probs_arr_full=np.full(len(mat), 1.0 / len(mat)),
             seed=seed, source=os.path.basename(hw_counts), definition="uniform random 2N_MO-bit strings, "
             "n = distinct strings in source, weight 1/n")
    w = mat.reshape(len(mat), 2, -1).sum(2)
    hw_w = hw.reshape(len(hw), 2, -1).sum(2)
    print(f"{out}: {len(mat)} strings, {n_qubits} qubits, seed {seed}; "
          f"equal-halves Hamming-weight fraction: uniform {np.mean(w[:, 0] == w[:, 1]):.4f}, "
          f"hardware {np.mean(hw_w[:, 0] == hw_w[:, 1]):.4f}")
    return out, n_qubits, n


def emit(name, basis, n_shots, backend, method, layers, spb, maxiter, K, counts_path, outdir, manifest):
    stem = f"{n_shots}_{name}_{basis}_L{layers}_real_{backend}_{method}"
    d = os.path.join(name, basis, f"L{layers}")
    energy = os.path.join(d, f"{stem}_{TAG}_{_v2['V2_TAG']}_energy_{spb}spb_{maxiter}maxiter_{K}batches.json")
    if os.path.exists(energy):
        print(f"exists, skipped: {energy}")
        return
    row = _v2["all_params"].loc[(name, basis)]
    general_name = f"{_v2['V2_TAG']}_{TAG}_{stem}_{spb}spb_{maxiter}maxiter_{K}batches"
    cluster, account = _v2["target"](name, n_shots)
    job_dir = os.path.join(outdir, f"{cluster}_{account}")
    os.makedirs(job_dir, exist_ok=True)
    with open(os.path.join(job_dir, f"{general_name}_post_process.py"), "w") as f:
        f.write(_v2["input_template_v2"].format(
            structure=str(row["structure"]), basis=basis, active_space=eval(row["active_space"]),
            sym=str(row["sym"]), spin_sq=int(row["spin_sq"]), charge=int(row["charge"]),
            n_froz=int(row["n_froz"]), distributed=(method == "dLUCJ"), layers=layers, backend=backend,
            samples_per_batch=spb, max_iterations=maxiter, num_batches=K, n_shots=n_shots, name=name,
            method=method, counts_path=counts_path, old_energy_file="", new_energy_file=energy))
    res = _v2["resources"](name, n_shots, K)
    script = os.path.join(job_dir, f"{general_name}_run.sh")
    with open(script, "w") as f:
        f.write(_v2["slurm_template"].format(
            job_id=general_name, input_name=f"{general_name}_post_process", job_dir=job_dir,
            n_jobs=res["cpus"], mem_gb=res["mem_gb"], account=account, env=_v2["ENV"][cluster],
            launch=_v2["LAUNCH"][cluster], dice_launcher=_v2["DICE_LAUNCHER"][cluster],
            time=f"{res['hours'] // 24}-{res['hours'] % 24:02d}:00:00"))
    os.chmod(script, 0o755)
    manifest.setdefault(job_dir, []).append(os.path.basename(script))
    print(f"{cluster}/{account}: {general_name}  ({res['cpus']} cpu, {res['mem_gb']} GB, {res['hours']} h)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("name"); ap.add_argument("basis"); ap.add_argument("n_shots", type=int)
    ap.add_argument("backend"); ap.add_argument("method", choices=["LUCJ", "dLUCJ"])
    ap.add_argument("--layers", type=int, default=1)
    ap.add_argument("--spb", type=int, default=20000)
    ap.add_argument("--maxiter", type=int, default=10)
    ap.add_argument("--K", default="10,15,20", help="comma-separated num_batches")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default="uniform_jobs")
    a = ap.parse_args()

    stem = f"{a.n_shots}_{a.name}_{a.basis}_L{a.layers}_real_{a.backend}_{a.method}"
    hw_counts = os.path.join(a.name, a.basis, f"L{a.layers}", f"{stem}_counts.npz")
    if not os.path.exists(hw_counts):
        raise SystemExit(f"no hardware counts: {hw_counts}")
    counts_path, _, _ = make_counts(hw_counts, a.seed)
    manifest = {}
    for K in (int(k) for k in a.K.split(",")):
        emit(a.name, a.basis, a.n_shots, a.backend, a.method, a.layers, a.spb, a.maxiter, K,
             counts_path, a.outdir, manifest)
    for job_dir, scripts in manifest.items():
        with open(os.path.join(job_dir, "manifest.txt"), "a") as f:
            f.write("\n".join(scripts) + "\n")
    print(f"\n{sum(map(len, manifest.values()))} jobs written under {a.outdir}/ (NOT submitted)")
