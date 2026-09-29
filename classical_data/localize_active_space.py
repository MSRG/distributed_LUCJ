"""Write an FCIDUMP in split-localized active orbitals ordered along the molecule, for DMRG.

    python localize_active_space.py <case_dir> <hardware_FCIDUMP> <out_FCIDUMP>

<case_dir> holds the input.py of a classical reference run (structure, basis, active_space, sym, spin_sq,
charge, n_froz). The RHF and active space are rebuilt, the active occupied and active virtual orbitals are
localized separately (Pipek-Mezey), and all active orbitals are sorted by their centroid along the long axis
of the molecule, as in Hachmann et al., J. Chem. Phys. 127, 134309 (2007).

A rotation within the active space leaves the CASCI/DMRG energy unchanged, so the result is checked against
the hardware FCIDUMP (the Hamiltonian of the SQD runs) through rotation invariants: the core energy, the
spectrum of the one-electron integrals and the norm of the two-electron integrals. The file is only written
if they agree.
"""
import ast
import os
import sys

import numpy as np
from pyscf import ao2mo, gto, lo, mcscf, scf
from pyscf.tools import fcidump

case_dir, hw_fcidump, out = sys.argv[1:4]
KEYS = ("structure", "basis", "active_space", "sym", "spin_sq", "charge", "n_froz")
cfg = {}
for node in ast.parse(open(os.path.join(case_dir, "input.py")).read()).body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and getattr(node.targets[0], "id", None) in KEYS:
        cfg[node.targets[0].id] = eval(compile(ast.Expression(node.value), "input.py", "eval"), {"range": range})
structure = os.path.normpath(os.path.join(case_dir, cfg["structure"]))
act = list(cfg["active_space"])

mol = gto.M(atom=structure, basis=cfg["basis"], symmetry=cfg["sym"], spin=cfg["spin_sq"], charge=cfg["charge"], verbose=0)
mf = scf.RHF(mol)
mf.max_cycle = 500
mf.kernel()
if not mf.converged:
    sys.exit("RHF did not converge")

ncas = len(act)
nelecas = int(round(mf.mo_occ[act].sum()))
nocc_act = nelecas // 2
C = mf.mo_coeff.copy()
occ_idx, vir_idx = act[:nocc_act], act[nocc_act:]
L_occ = lo.PM(mol, C[:, occ_idx]).kernel()
L_vir = lo.PM(mol, C[:, vir_idx]).kernel()
L = np.hstack([L_occ, L_vir])

# order along the long axis of the molecule (principal axis of the atomic positions)
xyz = mol.atom_coords()
axis = np.linalg.svd(xyz - xyz.mean(0))[2][0]
r = mol.intor_symmetric("int1e_r")
centroid = np.stack([np.einsum("pi,pq,qi->i", L, r[k], L) for k in range(3)], axis=1)   # <i|r|i>, bohr
order = np.argsort(centroid @ axis)
C[:, act] = L[:, order]

cas = mcscf.CASCI(mf, ncas, nelecas)
h1, ecore = cas.get_h1cas(C)          # uses C[:, ncore:ncore+ncas]; ncore = n_froz for these closed-shell cases
if cas.ncore != cfg["n_froz"] or act != list(range(cas.ncore, cas.ncore + ncas)):
    sys.exit(f"active space {act[0]}..{act[-1]} is not the default CASCI window (ncore={cas.ncore}); not supported")
h2 = ao2mo.restore(1, cas.get_h2cas(C), ncas)

hw = fcidump.read(hw_fcidump)
h1_hw, g2_hw = hw["H1"], ao2mo.restore(1, hw["H2"], hw["NORB"])
checks = {
    "norb": abs(hw["NORB"] - ncas),
    "nelec": abs(hw["NELEC"] - nelecas),
    "E_core": abs(hw["ECORE"] - ecore),
    "h1 spectrum": np.max(np.abs(np.linalg.eigvalsh(h1_hw) - np.linalg.eigvalsh(h1))),
    "|h2|": abs(np.linalg.norm(g2_hw) - np.linalg.norm(h2)),
}
for k, v in checks.items():
    print(f"{k:12s} difference {v:.3e}")
if any(v > 1e-6 for v in checks.values()):
    sys.exit("rebuilt active space does not match the hardware FCIDUMP; not writing")

fcidump.from_integrals(out, h1, h2, ncas, nelecas, nuc=ecore, ms=cfg["spin_sq"])
spread = centroid[order] @ axis
print(f"wrote {out}: {ncas} localized orbitals ordered along the long axis ({spread.min():.1f} to {spread.max():.1f} bohr)")
