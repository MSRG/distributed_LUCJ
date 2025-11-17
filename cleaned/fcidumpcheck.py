#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import os
import pandas as pd
import numpy as np
import networkx as nx
import pyscf
import pyscf.cc
import pyscf.mcscf
from pyscf.tools import molden
import ffsim
import jax
import matplotlib.pyplot as plt
import json
from joblib import Parallel, delayed
from functools import partial


# In[ ]:





# In[ ]:


df = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)


# In[ ]:


for _, row in df.iterrows():
    rowdict = row.to_dict()
    structure = f"../experiments/{rowdict['structure']}"
    basis = rowdict['basis']
    sym = rowdict['sym']
    spin_sq = rowdict['spin_sq']
    charge = rowdict['charge']
    n_froz = rowdict['n_froz']
    active_space = eval(rowdict['active_space'])
    name = rowdict['name']


    if spin_sq==0:
        open_shell=False
    else:
        open_shell=True

    num_orbitals = None
    n_electrons = None

    mol = pyscf.gto.Mole()
    mol.build(
        atom=structure,
        basis=basis,
        symmetry=sym,
        spin=spin_sq,
        charge=charge
    )

    # Run Hartree-Fock

    if open_shell:
        scf = pyscf.scf.UHF(mol).run()
    else:
        scf = pyscf.scf.RHF(mol).run()

    # Number of frozen orbitals
    n_frozen = n_froz    

    # Determine number of orbitals
    if num_orbitals is not None:
        num_orbitals = num_orbitals
    elif active_space is not None:
        num_orbitals = len(active_space)
    else:
        num_orbitals = mol.nao_nr() - n_frozen

    # Determine number of electrons
    if n_electrons is not None:
        n_electrons = n_electrons
    elif active_space is not None:
        active_space = active_space
        mo_occ = scf.mo_occ
        if open_shell:
            n_electrons = int(sum(mo_occ[0][active_space]) + sum(mo_occ[1][active_space]))
        else:
            n_electrons = int(sum(mo_occ[active_space]))
    else:
        n_electrons = mol.tot_electrons() - 2 * n_frozen

    # Save the orbitals to file
    # if save_molden:
    #     with open(f"{os.path.basename(structure).replace('.xyz','')}.molden", 'w') as f1:
    #         molden.header(mol, f1)
    #         molden.orbital_coeff(mol, f1, scf.mo_coeff, ene=scf.mo_energy, occ=scf.mo_occ)

    # Determine the number of alpha and beta electrons
    num_elec_a = (n_electrons + mol.spin) // 2
    num_elec_b = (n_electrons - mol.spin) // 2

    num_orbitals = num_orbitals
    n_electrons = n_electrons
    num_elec_a = num_elec_a
    num_elec_b = num_elec_b

    # Use CASCI code to create the one- and two-electron integrals
    # We also grab the nuclear repulsion energy here
    cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons)

    if active_space is None:
        active_space = list(range(cas.ncore,cas.ncore+cas.ncas))
        active_space = active_space
    else:
        active_space = active_space

    mo = cas.sort_mo(active_space, base=0)
    hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
    eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals)        


    pyscf.tools.fcidump.from_mcscf(cas, "FCIDUMP")
    mf_as = pyscf.tools.fcidump.to_scf("FCIDUMP")

    hcore_loaded = mf_as.get_hcore()
    eri_loaded = pyscf.ao2mo.restore(1, mf_as._eri, num_orbitals)
    nuclear_repulsion_energy_loaded = mf_as.mol.energy_nuc()

    assert np.isclose(nuclear_repulsion_energy_loaded , nuclear_repulsion_energy), "nuclear_repulsion_energy not the same"
    assert np.isclose(hcore_loaded , hcore).all(), "hcore not the same"
    assert np.isclose(eri_loaded , eri).all(), "eri not the same"    


