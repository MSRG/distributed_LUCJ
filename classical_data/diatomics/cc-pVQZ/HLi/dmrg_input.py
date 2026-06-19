import os
import pandas as pd
from dlucj.classical import run_DMRG

structure = '../../../../experiments/molecules/diatomics/HLi.xyz'
basis = 'cc-pVQZ'
active_space = range(1, 6)
sym = 'c2v'
spin_sq = 0
charge = 0
n_froz = 1
n_jobs = 8
out_csv = "dmrg_Energy.csv"

energy = run_DMRG(structure, basis, active_space, sym, spin_sq, charge, n_froz, n_jobs=n_jobs)
df = pd.DataFrame([{"energy": energy}])
df.to_csv(out_csv, index=False)
print("Done writing dmrg_Energy.csv")
