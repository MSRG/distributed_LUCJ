import os
import pandas as pd
from dlucj.classical import run_dice_addon

structure = '../../../../experiments/./molecules/n_acenes/dodecacene.xyz'
basis = 'STO-3G'
active_space = range(139, 189)
sym = 'D2h'
spin_sq = 0
charge = 0
n_froz = 139
n_jobs = 128
out_csv = "Energy.csv"

# Skip if already computed
if os.path.exists(out_csv):
    print("Skipping because Energy.csv already exists.")
else:
    df = run_dice_addon(structure, basis, active_space, sym, spin_sq, charge, n_froz,n_jobs)
    df.to_csv(out_csv, index=False)
    print("Done writing Energy.csv")
