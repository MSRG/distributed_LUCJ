import os
import pandas as pd
from dlucj.classical import run_dice_addon

structure = '../../../../experiments/molecules/n_acenes/henicosacene.xyz'
basis = 'STO-3G'
active_space = range(238, 324)
sym = "D2h" 
spin_sq = 0
charge = 0
n_froz = 238

n_jobs = None

if n_jobs is None:
    # Use the SLURM-allocated number of tasks
    n_jobs = os.environ.get("SLURM_NTASKS")

out_csv = "Energy.csv"


df = run_dice_addon(structure, basis, active_space, sym, spin_sq, charge, n_froz,n_jobs)
df.to_csv(out_csv, index=False)
print("Done writing Energy.csv")
