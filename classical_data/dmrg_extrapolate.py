"""Extrapolated DMRG reference energy from a hardware-run FCIDUMP.

    python dmrg_extrapolate.py <FCIDUMP> <out.csv> [--max-m 4000] [--threads 64] [--mem-gb 200]

Uses the FCIDUMP written by the hardware runs, i.e. the same active-space Hamiltonian as the SQD energies.
block2 DMRG, SU(2) spin adaptation, no point-group symmetry, Fiedler orbital ordering.

1. Warm-up: bond dimension raised stepwise to --max-m with decreasing noise.
2. Reverse schedule: noiseless sweeps at decreasing bond dimension M; the energy and the largest discarded
   weight of the last sweep at each M are recorded.
3. Extrapolation: linear fit E(dw) = E0 + a*dw over the reverse points; E0 is the extrapolated energy and
   |E0 - E(max M)| / 5 its uncertainty (the usual convention).

Writes one row per reverse-schedule M plus a final 'extrapolated' row. The variational energy at max M is an
upper bound; the extrapolated energy is not.
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
from pyscf import ao2mo
from pyscf.tools import fcidump

ap = argparse.ArgumentParser()
ap.add_argument("fcidump")
ap.add_argument("out")
ap.add_argument("--max-m", type=int, default=4000)
ap.add_argument("--reverse", type=str, default=None,
                help="comma-separated reverse-schedule bond dimensions (default: max-m down to max-m/4)")
ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("OMP_NUM_THREADS", 4))))
ap.add_argument("--mem-gb", type=float, default=None, help="block2 stack memory (default: 80%% of the SLURM allocation, else 8 GB)")
ap.add_argument("--scratch", default=os.environ.get("SLURM_TMPDIR", "dmrg_scratch"))
ap.add_argument("--order", choices=("fiedler", "none"), default="fiedler",
                help="orbital ordering; 'none' keeps the FCIDUMP order (e.g. localized orbitals already sorted along the chain)")
args = ap.parse_args()

d = fcidump.read(args.fcidump)
norb, nelec, ms2, ecore = d["NORB"], d["NELEC"], d["MS2"], d["ECORE"]
h1 = d["H1"]
g2 = ao2mo.restore(1, d["H2"], norb)
print(f"{os.path.basename(args.fcidump)}: {nelec}e, {norb}o, 2S={ms2}, E_core={ecore:.8f}", flush=True)

if args.mem_gb is None:
    slurm_mb = int(os.environ.get("SLURM_MEM_PER_CPU", 0)) * int(os.environ.get("SLURM_CPUS_PER_TASK", 1))
    args.mem_gb = 0.8 * slurm_mb / 1024 if slurm_mb else 8.0

from pyblock2.driver.core import DMRGDriver, SymmetryTypes  # noqa: E402

os.makedirs(args.scratch, exist_ok=True)
driver = DMRGDriver(scratch=args.scratch, symm_type=SymmetryTypes.SU2, n_threads=args.threads,
                    stack_mem=int(args.mem_gb * 1024 ** 3))
driver.initialize_system(n_sites=norb, n_elec=nelec, spin=ms2, orb_sym=None)

# Fiedler ordering of the orbitals (reduces the entanglement DMRG has to carry along the chain)
if args.order == "fiedler":
    idx = driver.orbital_reordering(h1, g2)
    h1 = h1[idx][:, idx]
    g2 = g2[idx][:, idx][:, :, idx][:, :, :, idx]
mpo = driver.get_qc_mpo(h1e=h1, g2e=g2, ecore=ecore, iprint=0)

# 1. warm-up
steps = [m for m in (250, 500, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000) if m < args.max_m] + [args.max_m]
bond_dims, noises = [], []
for k, m in enumerate(steps):
    bond_dims += [m] * 4
    noises += [1e-4 if k < 2 else 1e-5] * 2 + [1e-6] * 2
bond_dims += [args.max_m] * 4
noises += [0.0] * 4
thrds = [1e-8] * len(bond_dims)
t0 = time.time()
ket = driver.get_random_mps(tag="GS", bond_dim=steps[0], nroots=1)
e_warm = driver.dmrg(mpo, ket, n_sweeps=len(bond_dims), bond_dims=bond_dims, noises=noises, thrds=thrds, iprint=1)
print(f"warm-up done: E = {e_warm:.10f} at M = {args.max_m} ({(time.time() - t0) / 3600:.2f} h)", flush=True)

# 2. reverse schedule
rev = [int(x) for x in args.reverse.split(",")] if args.reverse else \
      sorted({args.max_m, int(args.max_m * 0.75), int(args.max_m * 0.5), int(args.max_m * 0.375), int(args.max_m * 0.25)}, reverse=True)
rows = []
for m in rev:
    e = driver.dmrg(mpo, ket, n_sweeps=2, bond_dims=[m, m], noises=[0.0, 0.0], thrds=[1e-9, 1e-9], iprint=0)
    dw = float(np.max(driver._dmrg.sweep_discarded_weights))   # per-site weights of the last sweep; max = block2's "DW"
    rows.append(dict(stage="reverse", M=m, energy=float(e), discarded_weight=dw))
    print(f"M = {m:6d}  E = {e:.10f}  dw = {dw:.3e}", flush=True)

# 3. extrapolation to zero discarded weight
r = pd.DataFrame(rows)
fit = np.polyfit(r.discarded_weight, r.energy, 1)
e0 = float(fit[1])
e_max = float(r.loc[r.M.idxmax(), "energy"])
err = abs(e0 - e_max) / 5
resid = float(np.sqrt(np.mean((np.polyval(fit, r.discarded_weight) - r.energy) ** 2)))
rows.append(dict(stage="extrapolated", M=np.nan, energy=e0, discarded_weight=0.0, uncertainty=err, fit_rms=resid,
                 E_maxM=e_max, norb=norb, nelec=nelec, ms2=ms2, hours=(time.time() - t0) / 3600))
pd.DataFrame(rows).to_csv(args.out, index=False)
print(f"extrapolated E = {e0:.8f} +/- {err * 1e3:.3f} mEh (E(M={r.M.max()}) = {e_max:.8f}, "
      f"extrapolation {abs(e0 - e_max) * 1e3:.3f} mEh, fit rms {resid * 1e3:.4f} mEh)", flush=True)
