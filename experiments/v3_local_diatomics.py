"""Run the diatomic dLUCJ v3 reruns (signed counts, saved FCIDUMP, sqd_seed=12345) on this machine.

Uses the job template of diatomic_solvers_rerun.py for every (molecule, basis, L) with signed ibm_aachen
dLUCJ counts. PySCF for every case (the manuscript solver); Fulqrum too for closed shells, because
dlucj.fulqum_sqd is closed-shell only. Dice is skipped (not installed locally). Writes
*_v3_energy_..._pyscf.txt and *_v3_<mode>_energy_..._fulqrum.txt next to the old files; cases whose v3
files exist are skipped, so the script can be restarted.

    python v3_local_diatomics.py [workers] [negative_weights] [--data <experiments dir with the runs>]
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from diatomic_solvers_rerun import input_template  # noqa: E402


def job(row, layers, mode, jobdir):
    name, basis = row["name"], row["basis"]
    stem = f"{name}/{basis}/L{layers}/10000_{name}_{basis}_L{layers}_real_ibm_aachen_dLUCJ"
    if not os.path.exists(stem + "_signed_counts.npz"):
        return None
    solvers = ["pyscf"] + (["fulqrum"] if int(row["spin_sq"]) == 0 else [])
    todo = [s for s in solvers if not os.path.exists(
        f"{stem}_{'v3_' + mode if s == 'fulqrum' else 'v3'}_energy_10000spb_10maxiter_15batches_{s}.txt")]
    if not todo:
        return None
    script = os.path.join(jobdir, f"{name}_{basis}_L{layers}.py")
    with open(script, "w") as f:
        f.write(input_template.format(
            structure=row["structure"], basis=basis, active_space=row["active_space"], sym=row["sym"],
            spin_sq=row["spin_sq"], charge=row["charge"], n_froz=row["n_froz"], distributed=True,
            layers=layers, name=name, n_dice_jobs=1, negative_weights=mode, sqd_seed=12345))
    return script, ",".join(todo)


def run(args):
    script, solvers = args
    env = dict(os.environ, SOLVERS=solvers, OMP_NUM_THREADS="1",
               PYTHONPATH=REPO + os.pathsep + os.environ.get("PYTHONPATH", ""))
    with open(script[:-3] + ".log", "w") as log:
        r = subprocess.run([sys.executable, script], env=env, cwd=os.environ["V3_DATA"], stdout=log, stderr=subprocess.STDOUT)
    return os.path.basename(script), r.returncode


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("workers", type=int, nargs="?", default=8)
    ap.add_argument("mode", nargs="?", default="abs", choices=["clip", "nearest", "abs"])
    ap.add_argument("--data", default=HERE, help="experiments/ folder that holds the run files")
    a = ap.parse_args()
    os.chdir(a.data)
    os.environ["V3_DATA"] = os.path.abspath(a.data)
    jobdir = os.path.join(a.data, "v3_jobs", "local_diatomics")
    os.makedirs(jobdir, exist_ok=True)
    params = pd.read_excel("updated_diatomics_parameters.xlsx", index_col=0)
    jobs = [j for _, r in params.iterrows() for L in (1, 3) if (j := job(r, L, a.mode, jobdir))]
    print(len(jobs), "jobs", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        for name, rc in ex.map(run, jobs):
            print(("ok   " if rc == 0 else f"FAIL {rc} ") + name, flush=True)
    print("ALL DONE", flush=True)
