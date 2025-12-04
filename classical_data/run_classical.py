#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import sys
# !{sys.executable} -m pip install cupy
import pyscf
import pyscf.cc
import pyscf.mcscf
import ffsim
try:
    from qiskit_addon_dice_solver import solve_sci
except ModuleNotFoundError as e:
    print(f'{e} not found Using PySCF')
    from qiskit_addon_sqd.fermion import solve_sci

from qiskit import QuantumCircuit, QuantumRegister
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit import QuantumCircuit, transpile
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.primitives import StatevectorSampler
from qiskit_ibm_runtime import SamplerV2 as Sampler
from qiskit.visualization import plot_circuit_layout
from qiskit_aer import AerSimulator
from qiskit.transpiler import CouplingMap
from qiskit_ibm_runtime.fake_provider import FakeQuebec
import matplotlib.pyplot as plt
import numpy as np
from itertools import combinations
import pandas as pd
import re
import networkx as nx
import numpy as np
from pyscf.tools import molden
from glob import glob
import matplotlib.pyplot as plt 
import seaborn as sns
import os
from sklearn.metrics import mean_absolute_error
from tqdm.notebook import tqdm


# In[ ]:


# Pull from .pyscf_conf.py
from pyscf import __config__
print(getattr(__config__, 'MAX_MEMORY'))


# In[ ]:


def run_classical(structure,
                  basis,
                  active_space,
                  sym,
                  spin_sq,
                  charge,
                  n_froz

                 ):
    mol = pyscf.gto.Mole()
    mol.build(
        atom=structure,
        basis=basis,
        symmetry=sym,
        spin=spin_sq,
        charge=charge
    )
    mol.verbose = 0
    s = spin_sq / 2
    total_spin = s * (s + 1)  

    if spin_sq==0:
        open_shell=False
    else:
        open_shell=True

    if open_shell:
        scf = pyscf.scf.UHF(mol).run()
    else:
        scf = pyscf.scf.RHF(mol).run()



    # Number of frozen orbitals
    n_frozen = n_froz    

    # Determine number of orbitals

    num_orbitals = len(active_space)


    active_space = active_space
    mo_occ = scf.mo_occ
    if open_shell:
        n_electrons = int(sum(mo_occ[0][active_space]) + sum(mo_occ[1][active_space]))
    else:
        n_electrons = int(sum(mo_occ[active_space]))

    # Determine the number of alpha and beta electrons
    num_elec_a = (n_electrons + mol.spin) // 2
    num_elec_b = (n_electrons - mol.spin) // 2

    num_orbitals = num_orbitals
    n_electrons = n_electrons
    num_elec_a = num_elec_a
    num_elec_b = num_elec_b

    nelec = (num_elec_a,num_elec_b)
    # Use CASCI code to create the one- and two-electron integrals
    # We also grab the nuclear repulsion energy here
    cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons).run()


    mo = cas.sort_mo(active_space, base=0)
    hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
    eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals) 

    # α and β determinants
    orb_range = range(num_orbitals)
    astrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_a)
    bstrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_b)
    try:
        SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin,temp_dir='./',clean_temp_dir=True,mpirun_options= ["-quiet", "-np", "8"])
    except TypeError as e:
        print(f"Error {e}\nRemoving Dice mpirun options")
        SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin)

    dice_sci_e = SCIResult.energy + nuclear_repulsion_energy

    name = os.path.basename(structure).replace(".xyz","")
    datadf = pd.DataFrame.from_dict({"HF":scf.e_tot,"CASCI":cas.e_tot,"SCI":dice_sci_e},orient='index').reset_index().rename(columns={"index":"Method",0:"Energy"})

    datadf["Name"] = name
    datadf['Basis Set'] = basis
    return datadf


# In[ ]:


diatomic_params = pd.read_excel("../experiments/updated_diatomics_parameters.xlsx",index_col=0)
# refDF = pd.read_excel("./diatomics/energies.xlsx",index_col=0)
diatomic_params
# ref = []
# for _, row in tqdm(diatomic_params.iterrows()):
#     rowdict = row.to_dict()
#     structure = os.path.join("../experiments/",str(rowdict['structure']))
#     basis = str(rowdict['basis'])
#     sym = str(rowdict['sym'])
#     spin_sq = int(rowdict['spin_sq'])
#     charge = int(rowdict['charge'])
#     n_froz  = int(rowdict['n_froz'])
#     active_space = eval(rowdict['active_space'])
#     ref.append(run_classical(structure,basis,active_space,sym,spin_sq,charge,n_froz))

# # refdf_new = pd.concat(ref).reset_index(drop=True)
# # refdf_new.to_excel("./diatomics/energies.xlsx")    


# In[ ]:


diatomic_params = pd.read_excel("../experiments/updated_diatomics_parameters.xlsx",index_col=0)
refDF = pd.read_excel("./diatomics/energies.xlsx",index_col=0)

ref = []
for _, row in tqdm(diatomic_params.iterrows()):
    rowdict = row.to_dict()
    structure = os.path.join("../experiments/",str(rowdict['structure']))
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    ref.append(run_classical(structure,basis,active_space,sym,spin_sq,charge,n_froz))

refdf_new = pd.concat(ref).reset_index(drop=True)
refdf_new.to_excel("./diatomics/energies.xlsx")    


# In[ ]:


hchains_params = pd.read_excel("../experiments/h2n_parameters.xlsx",index_col=0)


ref = []

for _, row in tqdm(hchains_params.iterrows()):
    rowdict = row.to_dict()
    structure = os.path.join("../experiments/",str(rowdict['structure']))
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    print(structure,basis,active_space,sym,spin_sq,charge,n_froz)
    ref.append(run_classical(structure,basis,active_space,sym,spin_sq,charge,n_froz))

refdf_new = pd.concat(ref).reset_index(drop=True)
refdf_new.to_excel("./hchains/energies.xlsx")        


# In[ ]:


nacene_params = pd.read_excel("../experiments/nacenes_parameters.xlsx",index_col=0)

nacene_params = nacene_params[nacene_params['basis']=='STO-3G']
nacene_params['name'] = [os.path.basename(structure).replace(".xyz","") for structure in nacene_params.structure]
nacene_params = nacene_params[nacene_params['name'].isin(['undecacene','dodecacene'])]

ref = []

for _, row in tqdm(nacene_params.iterrows()):
    rowdict = row.to_dict()
    structure = os.path.join("../experiments/",str(rowdict['structure']))
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz  = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    print(structure,basis,active_space,sym,spin_sq,charge,n_froz)
    ref.append(run_classical(structure,basis,active_space,sym,spin_sq,charge,n_froz))

refdf_new = pd.concat(ref).reset_index(drop=True)
refdf_new.to_excel("./nacenes/energies.xlsx")        


# In[ ]:


# Basis Set	Method	


# In[ ]:





# In[ ]:




