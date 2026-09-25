"""Rerun the diatomic DMRG reference on the circuit Hamiltonian, in C1 and spin-adapted.

    python dmrg_fcidump_rerun.py                 # run from classical_data/diatomics/<basis>/<molecule>/
    python dmrg_fcidump_rerun.py <basis> <mol>   # or name the case explicitly (paths are then relative to this file)

Why: the original DMRG energies (dmrg_input.py -> dlucj.classical.run_DMRG) fail in two ways.
  * C2v symmetry: block2 targets the wrong irrep, e.g. FLi lands 300+ mEh above RHF (see cc-pVTZ/FLi/dmrg_rerun.py).
  * Open shells: run_DMRG builds the active space from UHF orbitals, which a restricted DMRG solver cannot use
    consistently, so energies land up to 200 mEh below or 600 mEh above the exact state.
This script reads the FCIDUMP written by each hardware run (the circuits are built on the fly; the FCIDUMP records
their active-space Hamiltonian, the same one behind the SQD energies and E_FCI in
experiments/manuscript_data/diatomics.csv) and runs block2 DMRG with SU(2) symmetry at the target 2S and no point group.
It also computes the exact lowest target-spin eigenvalue of the same FCIDUMP (at most 4,900 determinants) as a check,
and the penalty-method (fix_spin_) FCI used for E_FCI in experiments/diatomic_control.py, for comparison.

Writes dmrg_fcidump_Energy.csv next to the case; never touches dmrg_Energy.csv.
"""
import os
import sys

import numpy as np
import pandas as pd
from pyscf import ao2mo, fci
from pyscf.tools import fcidump

HERE = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) == 3:
    basis, mol = sys.argv[1], sys.argv[2]
    case_dir = os.path.join(HERE, basis, mol)
else:
    case_dir = os.getcwd()
    basis, mol = os.path.basename(os.path.dirname(case_dir)), os.path.basename(case_dir)
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
FCIDUMP = os.path.join(REPO, 'experiments', mol, basis, 'L1', f'10000_{mol}_{basis}_L1_real_ibm_aachen_dLUCJ_FCIDUMP')
BOND_DIMS = [250] * 6 + [500] * 6 + [1000] * 12
NOISES = [1e-2] * 3 + [1e-3] * 3 + [1e-4] * 6 + [0.0] * 12   # large early noise: a single low-noise run got stuck for LiN/LiO
THRDS = [1e-10] * len(BOND_DIMS)
SEEDS, NROOTS = range(3), 3                                  # best of 3 random starts, 3-root sweeps to escape local minima

d = fcidump.read(FCIDUMP)
norb, nelec, ms2, ecore = d['NORB'], d['NELEC'], d['MS2'], d['ECORE']
h1 = d['H1']
g2 = ao2mo.restore(1, d['H2'], norb)
na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
print(f'{mol} {basis}: {nelec}e, {norb}o, 2S={ms2}, FCIDUMP={FCIDUMP}')

# Exact reference: lowest eigenvalue with the target S(S+1) among many Ms = S roots. The penalty method
# (fix_spin_, used for E_FCI in diatomic_control.py) lands on an excited state in some open-shell cases.
s = ms2 / 2
ndet = fci.cistring.num_strings(norb, na) * fci.cistring.num_strings(norb, nb)
solver = fci.direct_spin1.FCI()
solver.max_cycle, solver.conv_tol = 500, 1e-12
es, cs = solver.kernel(h1, g2, norb, (na, nb), ecore=ecore, nroots=min(40, ndet))
es, cs = np.atleast_1d(es), cs if isinstance(cs, list) else [cs]
match = [e for e, c in zip(es, cs) if abs(fci.spin_op.spin_square(c, norb, (na, nb))[0] - s * (s + 1)) < 1e-4]
e_fci = min(match) if match else np.nan
pen = fci.addons.fix_spin_(fci.direct_spin1.FCI(), ss=s * (s + 1))
pen.max_cycle, pen.conv_tol = 500, 1e-12
e_fci_fixspin = pen.kernel(h1, g2, norb, (na, nb), ecore=ecore, nroots=1)[0]

# DMRG, SU(2), no point-group symmetry: best of several noisy, multi-root starts
from pyblock2.driver.core import DMRGDriver, SymmetryTypes

scratch = os.path.join(os.environ.get('SLURM_TMPDIR', os.path.join(case_dir, 'dmrg_scratch')), f'{mol}_{basis}')
os.makedirs(scratch, exist_ok=True)
driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2,
                    n_threads=int(os.environ.get('OMP_NUM_THREADS', 4)))
driver.initialize_system(n_sites=norb, n_elec=nelec, spin=ms2, orb_sym=None)
mpo = driver.get_qc_mpo(h1e=h1, g2e=g2, ecore=ecore, iprint=0)
runs = []
for seed in SEEDS:
    np.random.seed(seed)
    ket = driver.get_random_mps(tag=f'GS{seed}', bond_dim=BOND_DIMS[0], nroots=NROOTS)
    e = driver.dmrg(mpo, ket, n_sweeps=len(BOND_DIMS), bond_dims=BOND_DIMS, noises=NOISES, thrds=THRDS, iprint=1)
    runs.append(float(np.min(np.atleast_1d(e))))
e_dmrg = min(runs)

old = os.path.join(case_dir, 'dmrg_Energy.csv')
row = dict(name=mol, basis=basis, norb=norb, nelec=nelec, ms2=ms2, FCI=e_fci, FCI_fixspin=e_fci_fixspin,
           DMRG_fcidump=e_dmrg, DMRG_spread_mEh=(max(runs) - min(runs)) * 1e3,
           DMRG_old=pd.read_csv(old)['energy'].iloc[-1] if os.path.exists(old) else np.nan)
pd.DataFrame([row]).to_csv(os.path.join(case_dir, 'dmrg_fcidump_Energy.csv'), index=False)
print('\n'.join(f'{k:>13s} {v}' for k, v in row.items()))
print(f'DMRG - FCI: {(e_dmrg - e_fci) * 1e3:+.6f} mEh; DMRG_old - FCI: {(row["DMRG_old"] - e_fci) * 1e3:+.3f} mEh')
