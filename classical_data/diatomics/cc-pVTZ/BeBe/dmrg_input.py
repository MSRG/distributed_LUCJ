import os
import pandas as pd
from dlucj.classical import run_DMRG

structure = '../../../../experiments/molecules/diatomics/BeBe.xyz'
basis = 'cc-pVTZ'
active_space = range(2, 10)
sym = 'c2v'
spin_sq = 2
charge = 0
n_froz = 2
n_jobs = 8
out_csv = "dmrg_Energy.csv"

energy = run_DMRG(structure, basis, active_space, sym, spin_sq, charge, n_froz, n_jobs=n_jobs)
df = pd.DataFrame([{"energy": energy}])
df.to_csv(out_csv, index=False)
print("Done writing dmrg_Energy.csv")
