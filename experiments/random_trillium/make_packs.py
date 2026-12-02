"""Pack the random-control jobs that have not started on any cluster into whole-node Trillium jobs.

    python random_trillium/make_packs.py   (run from experiments/)

Reads random_trillium/todo_20261105.txt (lines: "<cluster> <job name>", the cluster whose local script copy is used).
H34 1M K=25/30 runs took 21-22 h on 64 Narval cores, so they go 2 per node (96 cores each); the rest
go 3 per node (64 cores each). Peak RSS of finished H26/H34 random runs is 85-113 GB, so memory is not
the limit on a 192-core Trillium node. The other copies stay queued (no dedup for these pairs).
"""
import csv, re, shutil

todo = [l.split() for l in open("random_trillium/todo_20261105.txt") if l.strip()]
big = [t for t in todo if re.search(r"RANDOM_1000000_.*_(25|30)batches$", t[1])]
rest = [t for t in todo if t not in big]
# longest first so similar runtimes share a node
key = lambda t: (int(re.search(r"_(\d+)batches$", t[1]).group(1)), t[1].split("_")[1])
packs = [big[i:i + 2] for i in range(0, len(big), 2)]
rest.sort(key=key, reverse=True)
packs += [rest[i:i + 3] for i in range(0, len(rest), 3)]

head = """#!/bin/bash
#SBATCH --account=def-jacobsen
#SBATCH --job-name=randpack_tri_{n:02d}
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --output=random_trillium/randpack_tri_{n:02d}.o%j
# {k} random-control jobs, duplicated from the Nibi/Narval/Rorqual queues (those copies stay queued).
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
source $HOME/scratch/env_distributed_LUCJ/bin/activate
# $HOME is read-only on Trillium compute nodes
export XDG_CACHE_HOME=/scratch/gjones/.cache MPLCONFIGDIR=/scratch/gjones/.cache/mpl
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export PYTHONPATH=$HOME/scratch/distributed_LUCJ:$PYTHONPATH
cd $HOME/scratch/distributed_LUCJ/experiments
"""
rows = []
for n, p in enumerate(packs):
    c = 192 // len(p)
    lines = [head.format(n=n, k=len(p))]
    for i, (cl, name) in enumerate(p):
        shutil.copy(f"{cl}/{name}_post_process.py", f"random_trillium/{name}_post_process.py")
        t = f"OMP_NUM_THREADS={c} OPENBLAS_NUM_THREADS={c} MKL_NUM_THREADS={c} NUMEXPR_NUM_THREADS={c} NUMEXPR_MAX_THREADS={c}"
        lines.append(f"{t} \\\n  taskset -c {i*c}-{(i+1)*c-1} python random_trillium/{name}_post_process.py "
                     f"> random_trillium/{name}.log 2>&1 &\n")
        rows.append(dict(node=n, cores=c, job=name, script_from=cl))
    lines.append("wait\necho 'All packed jobs finished.'\n")
    open(f"random_trillium/randpack_tri_{n:02d}.sh", "w").write("".join(lines))
with open("random_trillium/random_trillium_pack.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(len(packs), "nodes,", len(rows), "jobs")
