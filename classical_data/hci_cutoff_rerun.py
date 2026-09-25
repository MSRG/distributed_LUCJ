"""Rerun the variational HCI reference of one case at a given selection cutoff (no PT2 correction).

    python hci_cutoff_rerun.py 1e-5        # run from classical_data/<set>/<basis>/<name>/, next to its input.py

The molecule, basis, active space, symmetry, spin, charge and frozen core are read from the case's input.py, so the
calculation is identical to the original HCI run (Energy.csv, addon default cutoff 5e-4, 10 iterations) except for
select_cutoff and max_iter. CASCI is not recomputed. Writes Energy_hci_<cutoff>.csv; never touches Energy.csv.
"""
import ast
import os
import sys

from dlucj.classical import run_dice_addon

MAX_ITER = 30           # addon default is 10; 30 for every cutoff (5e-4 included) so the cutoff is the only difference
KEYS = ('structure', 'basis', 'active_space', 'sym', 'spin_sq', 'charge', 'n_froz')

cutoff = float(sys.argv[1])
tree = ast.parse(open('input.py').read())
cfg = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and getattr(node.targets[0], 'id', None) in KEYS:
        cfg[node.targets[0].id] = eval(compile(ast.Expression(node.value), 'input.py', 'eval'), {'range': range})
missing = [k for k in KEYS if k not in cfg]
if missing:
    sys.exit(f'input.py is missing {missing}')

n_jobs = int(os.environ.get('SLURM_NTASKS', 1))
print(f"HCI rerun: {os.path.basename(cfg['structure'])} {cfg['basis']} select_cutoff={cutoff:g} max_iter={MAX_ITER} "
      f"n_jobs={n_jobs}")
df = run_dice_addon(**cfg, n_jobs=n_jobs, select_cutoff=cutoff, max_iter=MAX_ITER, casci=False)
df['select_cutoff'] = cutoff
df['max_iter'] = MAX_ITER
out = f'Energy_hci_{cutoff:.0e}.csv'
df.to_csv(out, index=False)
print(df.to_string(index=False))
print(f'Done writing {out}')
