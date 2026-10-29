"""Write SLURM scripts for the variational HCI reruns at three selection cutoffs (5e-4, 1e-5, 1e-6; 30 iterations).

    python make_hci_cutoff_jobs.py            # writes <set>/<basis>/<name>/run_hci_<cutoff>.sh and submit_hci_cutoffs.sh
    bash submit_hci_cutoffs.sh                # on Nibi, from classical_data/

Cases: the manuscript hydrogen chains (H2, H10, H18, H26, H34, H42, H50; STO-3G, cc-pVDZ, cc-pVTZ) and the four
polyacenes (STO-3G), each at select_cutoff 5e-4 (the addon default used for Energy.csv, rerun here with the same
max_iter=30 as the tighter cutoffs), 1e-5 and 1e-6. Resources are a first guess by size: the default-cutoff runs
already hold 1.5e8 (H50 STO-3G) to 7.4e8 (icosacene) determinants in the alpha x beta product space.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CUTOFFS = ['5e-04', '1e-05', '1e-06']            # 5e-4 is the addon default, rerun with max_iter=30 for consistency
CHAINS = ['H2', 'H10', 'H18', 'H26', 'H34', 'H42', 'H50']
ACENES = ['undecacene', 'dodecacene', 'icosacene', 'henicosacene']
CASES = ([('hchains', b, m) for b in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ') for m in CHAINS]
         + [('nacenes', 'STO-3G', a) for a in ACENES])


def resources(name):
    """(ntasks, mem per cpu in GB, time limit) by system size.

    2026-10-19: the 1e-05/1e-06 cutoff reruns OOM-killed 26 of 32 jobs, every one at ~100% of its
    requested memory (seff: e.g. 23911152 H26/STO-3G/1e-06 killed at 383.98/384GB; 23911184
    dodecacene/1e-06 killed at 671.97/672GB) -- a resource-sizing problem, not a code bug: this
    function sizes memory by system-size tier only, with no dependence on cutoff, even though a
    tighter cutoff keeps far more determinants. Bumped ~4x per tier as a first pass (no completed
    1e-06 run exists yet to size this exactly); still bounded well under the ~6TB cpularge_bynode_b*
    single-node ceiling.
    """
    if name in ('H2', 'H10', 'H18'):
        return 32, 5, '0-12:00:00'
    if name in CHAINS:
        return 64, 24, '3-00:00:00'
    return 96, 32, '5-00:00:00'


TEMPLATE = """#!/bin/bash
#SBATCH --time={time}
#SBATCH --account=rrg-jacobsen-ab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={ntasks}
#SBATCH --mem-per-cpu={mem}GB
#SBATCH --job-name="HCI{cutoff}/{basis}/{name}"
#SBATCH --error=job.e%J
#SBATCH --output=job.o%J

set -euo pipefail

module load python/3.11
module load StdEnv/2023
module load openmpi
module load symengine rust
module load hdf5
module load openblas

# primme (a dlucj dependency, built from source) links against -llapack -lblas at build time. On this toolchain
# (gcccore) OpenBLAS only ships libopenblas.so, not liblapack.so/libblas.so under those names -- the netlib-compat
# symlinks only exist under the llvm/intel flexiblas builds, which we don't want to switch to. So symlink them
# ourselves and put that directory first in LIBRARY_PATH (compile-time; LD_LIBRARY_PATH is runtime-only), before
# the pip installs below.
mkdir -p "$SLURM_TMPDIR/blaslibs"
ln -sf "$EBROOTOPENBLAS/lib/libopenblas.so" "$SLURM_TMPDIR/blaslibs/liblapack.so"
ln -sf "$EBROOTOPENBLAS/lib/libopenblas.so" "$SLURM_TMPDIR/blaslibs/libblas.so"
export LIBRARY_PATH=$SLURM_TMPDIR/blaslibs:$EBROOTOPENBLAS/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=$EBROOTOPENBLAS/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1

# shared env + the v2 dlucj checkout; the per-job pip install -e failed (ModuleNotFoundError: dlucj, 2026-10)
source /home/gjones/scratch/tmp_env/bin/activate
export PYTHONPATH=/scratch/gjones/distributed_LUCJ_v2:$PYTHONPATH
python -c "import dlucj; print(dlucj.__file__)" | grep -q "^/scratch/gjones/distributed_LUCJ_v2/"   # dlucj must come from the v2 checkout

echo "Running in directory: $(pwd)"
python {script} {cutoff} 2>&1 | tee hci_{cutoff}.log
echo "HCI {cutoff} complete for {basis}/{name}."
"""

submit = ['#!/bin/bash', '# Submit every HCI cutoff rerun (run from classical_data/).', 'top=$(pwd)']
for group, basis, name in CASES:
    d = os.path.join(HERE, group, basis, name)
    if not os.path.exists(os.path.join(d, 'input.py')):
        print('skip (no input.py):', d)
        continue
    ntasks, mem, time = resources(name)
    for c in CUTOFFS:
        path = os.path.join(d, f'run_hci_{c}.sh')
        open(path, 'w').write(TEMPLATE.format(time=time, ntasks=ntasks, mem=mem, cutoff=c, basis=basis, name=name,
                                              script='../../../hci_cutoff_rerun.py'))
        submit.append(f'cd "$top/{group}/{basis}/{name}" && sbatch run_hci_{c}.sh')
submit.append('cd "$top"')
open(os.path.join(HERE, 'submit_hci_cutoffs.sh'), 'w').write('\n'.join(submit) + '\n')
print(f'{len(submit) - 4} job scripts; submit with: bash submit_hci_cutoffs.sh')
