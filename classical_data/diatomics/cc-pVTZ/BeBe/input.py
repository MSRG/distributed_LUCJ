import os
import pandas as pd
from dlucj.classical import run_dice_addon

structure = '../../../../experiments/molecules/diatomics/BeBe.xyz'
basis = 'cc-pVTZ'
active_space = range(2, 10)
sym = 'c2v'
spin_sq = 2
charge = 0
n_froz = 2
n_jobs = 8
out_csv = "Energy.csv"

# Skip if already computed
if os.path.exists(out_csv):
    print("Skipping because Energy.csv already exists.")
else:
    df = run_dice_addon(structure, basis, active_space, sym, spin_sq, charge, n_froz,n_jobs = n_jobs)
    df.to_csv(out_csv, index=False)
    print("Done writing Energy.csv")
