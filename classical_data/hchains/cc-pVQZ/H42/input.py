import os
import pandas as pd
from dlucj.classical import run_dice_addon

structure = '../../../../experiments/molecules/hydrogen_chains/H42.xyz'
basis = 'cc-pVQZ'
active_space = range(0, 42)
sym = 'D2h'
# sym = 'Dooh'
spin_sq = 0
charge = 0
n_froz = 0


n_jobs = None

if n_jobs is None:
    # Use the SLURM-allocated number of tasks
    n_jobs = int(os.environ["SLURM_NTASKS"])
print("SLURM_NTASKS",n_jobs)   
    
out_csv = "Energy.csv"

# Skip if already computed
if os.path.exists(out_csv):
    print("Skipping because Energy.csv already exists.")
else:
    df = run_dice_addon(structure, basis, active_space, sym, spin_sq, charge, n_froz,n_jobs)
    df.to_csv(out_csv, index=False)
    print("Done writing Energy.csv")
