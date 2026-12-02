"""Rerun + diagnose DMRG for FLi (the original dmrg_Energy.csv sits 300+ mEh ABOVE RHF, which is impossible).

Writes dmrg_Energy_rerun.csv and never touches dmrg_Energy.csv. Steps:
  1. RHF (same settings as run_DMRG) + internal stability check -> compare to HF in Energy.csv
  2. Exact CASCI (PySCF FCI) on the SAME orbitals the DMRG sees -> compare to CASCI in Energy.csv
  3. DMRG in C2v (as before) and DMRG in C1 (no symmetry, so no irrep can be mis-targeted)
For 8e/8o, M=1000 DMRG is exact, so every energy in steps 2-3 should agree to ~1e-8 Eh.
"""
import os
import pandas as pd
from pyscf import gto, scf, mcscf, lib
from dlucj.classical import _load_dmrgscf

here = os.path.dirname(os.path.abspath(__file__))
basis = os.path.basename(os.path.dirname(here))          # .../<basis>/FLi/
structure = '../../../../experiments/molecules/diatomics/FLi.xyz'
active_space = list(range(2, 10))
ncas = len(active_space)
ref = pd.read_csv('Energy.csv').set_index('Method')['Energy']
old_dmrg = pd.read_csv('dmrg_Energy.csv')['energy'].iloc[-1]

mol = gto.M(atom=structure, basis=basis, symmetry='c2v', spin=0, charge=0, verbose=4)
mf = scf.RHF(mol).run()
e_hf_first = mf.e_tot
for it in range(5):                                      # follow internal instabilities to the lowest RHF
    mo_i, _, stable_i, _ = mf.stability(return_status=True)
    if stable_i:
        break
    mf = scf.RHF(mol).run(mf.make_rdm1(mo_i, mf.mo_occ))
print(f"RHF first {e_hf_first:.10f}  after stability {mf.e_tot:.10f}  Energy.csv HF {ref['HF']:.10f}")

nelec_tot = int(round(mf.mo_occ[active_space].sum()))
nelec = (nelec_tot // 2, nelec_tot // 2)
print('active electrons', nelec)

# 2. exact CASCI on the same orbitals
mc = mcscf.CASCI(mf, ncas, nelec)
mo = mc.sort_mo(active_space, base=0)
e_casci = mc.kernel(mo)[0]

# 3. DMRG
dmrgci = _load_dmrgscf()
mem_gb = int(int(os.environ.get('SLURM_MEM_PER_CPU', 4000)) * int(os.environ.get('SLURM_CPUS_PER_TASK', 1)) // 1000 * 0.85)
threads = int(os.environ.get('OMP_NUM_THREADS', 1))

def dmrg(mf_, mo_):
    m = mcscf.CASCI(mf_, ncas, nelec)
    m.fcisolver = dmrgci.DMRGCI(mf_.mol, maxM=1000, tol=1E-10)
    m.fcisolver.runtimeDir = lib.param.TMPDIR
    m.fcisolver.scratchDirectory = lib.param.TMPDIR
    m.fcisolver.mpiprefix = ''
    m.fcisolver.memory = mem_gb
    m.fcisolver.threads = threads
    if mf_.mol.symmetry:
        m.fcisolver.extraline = ['symmetrize_ints 1e-6']
    return m.kernel(mo_)[0]

e_dmrg_c2v = dmrg(mf, mo)

mol_c1 = mol.copy()
mol_c1.symmetry = False
mol_c1.build()
mf_c1 = scf.RHF(mol_c1)
mf_c1.mo_coeff, mf_c1.mo_occ, mf_c1.mo_energy, mf_c1.e_tot = mf.mo_coeff, mf.mo_occ, mf.mo_energy, mf.e_tot
e_dmrg_c1 = dmrg(mf_c1, mo)

row = dict(basis=basis, HF_ref=ref['HF'], HF_rerun=mf.e_tot, CASCI_ref=ref['CASCI'], CASCI_rerun=e_casci,
           DMRG_old=old_dmrg, DMRG_c2v=e_dmrg_c2v, DMRG_c1=e_dmrg_c1)
pd.DataFrame([row]).to_csv('dmrg_Energy_rerun.csv', index=False)
print('\n'.join(f"{k:>12s} {v}" for k, v in row.items()))
for k in ['HF_rerun', 'CASCI_rerun', 'DMRG_old', 'DMRG_c2v', 'DMRG_c1']:
    base = 'HF_ref' if k == 'HF_rerun' else 'CASCI_ref'
    print(f"{k:>12s} - {base}: {(row[k]-row[base])*1e3:+.6f} mEh")
