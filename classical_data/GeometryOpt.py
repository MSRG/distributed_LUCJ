#!/usr/bin/env python
# coding: utf-8

# In[ ]:


# Install required packages if not already present
# !pip install pyscf geometric

import numpy as np
from pyscf import gto, scf, dft, lib
from pyscf.geomopt.geometric_solver import optimize as geometric_optimize

# Set number of threads if desired
lib.num_threads(4)
# print("PySCF version:", gto.__version__)


# In[ ]:


def build_linear_acene(n_rings, cc_bond=1.40, ch_bond=1.09):
    """
    Build an idealized (D2h) starting geometry for a linear n-acene
    using a regular-hexagon ring geometry as a starting guess.
    """
    dx = cc_bond * np.cos(np.pi / 6.0)   # horizontal spacing between ring centers
    dy_top = cc_bond * np.sin(np.pi / 6.0)
    atoms = []

    n_c_columns = 2 * n_rings + 1
    y_top, y_bot = cc_bond / 2.0 + dy_top, -(cc_bond / 2.0 + dy_top)
    y_mid_top, y_mid_bot = cc_bond / 2.0, -cc_bond / 2.0

    for i in range(n_c_columns):
        x = i * dx
        if i % 2 == 0:
            atoms.append(("C", (x, y_mid_top, 0.0)))
            atoms.append(("C", (x, y_mid_bot, 0.0)))
        else:
            atoms.append(("C", (x, y_top, 0.0)))
            atoms.append(("C", (x, y_bot, 0.0)))

    for i in range(n_c_columns):
        is_fusion = (0 < i < n_c_columns - 1) and (i % 2 == 0)
        if is_fusion:
            continue
        x = i * dx
        if i % 2 == 0:
            y_h_top, y_h_bot = y_mid_top + ch_bond, y_mid_bot - ch_bond
        else:
            y_h_top, y_h_bot = y_top + ch_bond, y_bot - ch_bond
        atoms.append(("H", (x, y_h_top, 0.0)))
        atoms.append(("H", (x, y_h_bot, 0.0)))

    return atoms



# In[ ]:


n_rings = 21
atoms = build_linear_acene(n_rings)
print(f"Generated idealized geometry for {n_rings}-ring acene with {len(atoms)} atoms.")


# In[ ]:


# Setup PySCF Mole object with D2h symmetry detection enabled
basis_set = "6-31g*"

mol = gto.Mole()
mol.atom = atoms
mol.basis = basis_set
mol.charge = 0
mol.spin = 0          # Closed-shell singlet (2S = 0)
mol.symmetry = True   # Automatically detect D2h/C2h point group symmetry
mol.verbose = 4
mol.max_memory = 16000 # Memory in MB
mol.build()

print(f"Atoms: {mol.natm}")
print(f"Basis Functions: {mol.nao}")
print(f"Detected Point Group: {mol.groupname}")


# In[ ]:


def run_scf(mol, use_df=True, chkfile="acene.chk", level_shift=0.0):
    """
    Builds and configures the B3LYP restricted Kohn-Sham (RKS) object.
    """
    mf = dft.RKS(mol)
    mf.xc = "b3lyp"
    mf.conv_tol = 1e-9
    mf.conv_tol_grad = 3e-5
    mf.max_cycle = 200
    mf.level_shift = level_shift
    mf.diis_space = 12

    if use_df:
        mf = mf.density_fit()  # RI-J/K acceleration

    if chkfile:
        mf.chkfile = chkfile
        mf.init_guess = "chk"

    return mf

mf = run_scf(mol)


# In[ ]:


# Define convergence criteria matching typical tight DFT thresholds
conv_params = {
    "convergence_energy": 1e-6,     # Eh
    "convergence_grms": 3e-4,       # Eh/Bohr
    "convergence_gmax": 4.5e-4,     # Eh/Bohr
    "convergence_drms": 1.2e-3,     # Angstrom
    "convergence_dmax": 1.8e-3,     # Angstrom
}

print("Starting geometry optimization via geomeTRIC...")
mol_eq = geometric_optimize(mf, maxsteps=150, **conv_params)
print("Optimization complete!")


# In[ ]:


def write_xyz(path, mol, comment=""):
    coords = mol.atom_coords(unit="Angstrom")
    symbols = [mol.atom_symbol(i) for i in range(mol.natm)]
    with open(path, "w") as f:
        f.write(f"{mol.natm}\n{comment}\n")
        for s, (x, y, z) in zip(symbols, coords):
            f.write(f"{s:2s} {x: .8f} {y: .8f} {z: .8f}\n")

output_filename = f"henicosacene.xyz"
write_xyz(output_filename, mol_eq, comment=f"B3LYP/{basis_set} optimized {n_rings}-ring acene")
print(f"Optimized coordinates saved to {output_filename}")

# Quick view of the final atomic coordinates
coords = mol_eq.atom_coords(unit="Angstrom")
symbols = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
for s, (x, y, z) in zip(symbols, coords):
    print(f"{s:2s} {x:10.6f} {y:10.6f} {z:10.6f}")

