import os
import pandas as pd
from dlucj.classical import run_DMRG

structure = '../../../../experiments/./molecules/n_acenes/dodecacene.xyz'
basis = 'STO-3G'
active_space = range(139, 189)
sym = 'D2h'
spin_sq = 0
charge = 0
n_froz = 139
n_jobs = None
out_csv = "dmrg_Energy.csv"

energy = run_DMRG(structure, basis, active_space, sym, spin_sq, charge, n_froz, n_jobs=n_jobs)
df = pd.DataFrame([{"energy": energy}])
df.to_csv(out_csv, index=False)
print("Done writing dmrg_Energy.csv")
