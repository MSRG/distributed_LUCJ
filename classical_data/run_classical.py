#!/usr/bin/env python
# coding: utf-8

# In[1]:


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


# In[2]:


from dlucj.classical import run_dice_addon


# In[3]:


# Pull from .pyscf_conf.py
from pyscf import __config__
print(getattr(__config__, 'MAX_MEMORY'))


# In[4]:


spin_states = pd.read_excel('../experiments/molecules/diatomics/diatomic_scf_guess.xlsx')
# check_diatomics = pd.read_csv("../experiments/check_classical.csv")
check_diatomics = pd.read_csv("../experiments/largedevfromcasci.csv")


# In[5]:


def UHF_classical(structure,
              basis,
              active_space,
              sym,
              spin_sq,
              charge,
              n_froz):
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

    print(f"2S {spin_sq}")   
    print(f"S * (S+1) {total_spin}") 

    if open_shell:
        scf = pyscf.scf.UHF(mol).run()

    else:
        if np.sum(mol.nelec)<=30 and len(active_space)<=30:
            scf = pyscf.scf.RHF(mol).run()
        else:
            # Increase cycles and remove linear dependence
            mol.max_cycle = 500
            scf = pyscf.scf.RHF(mol).apply(pyscf.scf.addons.remove_linear_dep_).run()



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

    cas = pyscf.mcscf.UCASCI(scf, num_orbitals, n_electrons)
    mo = cas.sort_mo(active_space, base=0)
    if np.sum(nelec)<=20 and num_orbitals<=20:
        cas.kernel(mo)
        cas_e = cas.e_tot  # run with the same reordered MOs
    else:     
        cas_e = None
    return cas, scf


# In[6]:


def ROHF_classical(structure,
              basis,
              active_space,
              sym,
              spin_sq,
              charge,
              n_froz):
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

    print(f"2S {spin_sq}")   
    print(f"S * (S+1) {total_spin}") 

    if open_shell:
        scf = pyscf.scf.ROHF(mol).run()

    else:
        if np.sum(mol.nelec)<=30 and len(active_space)<=30:
            scf = pyscf.scf.RHF(mol).run()
        else:
            # Increase cycles and remove linear dependence
            mol.max_cycle = 500
            scf = pyscf.scf.RHF(mol).apply(pyscf.scf.addons.remove_linear_dep_).run()



    # Number of frozen orbitals
    n_frozen = n_froz    

    # Determine number of orbitals

    num_orbitals = len(active_space)


    active_space = active_space
    mo_occ = scf.mo_occ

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

    cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons)
    cas.max_memory = 36000 

    mo = cas.sort_mo(active_space, base=0)
    if np.sum(nelec)<=20 and num_orbitals<=20:
        cas.kernel(mo)
        cas_e = cas.e_tot  # run with the same reordered MOs
    else:     
        cas_e = None
    return cas, scf


# In[7]:


diadf = pd.read_excel("../experiments/updated_diatomics_parameters.xlsx",index_col=0).reset_index(drop=True)
h2ndf = pd.read_excel("../experiments/h2n_parameters.xlsx",index_col=0).reset_index(drop=True)
h2ndf = h2ndf[h2ndf['basis']!='cc-pVQZ']
h2ndf['size'] = [int(re.search(r'\d+',structure.split('/')[-1]).group()) for structure in h2ndf['structure']]
h2ndf.sort_values(by='size',inplace=True)


# In[8]:


h2ndf


# In[9]:


# ROHF_init = []
# for _, row in diadf[diadf['spin_sq']!=0].iterrows():
#     structure, basis, sym, S, spin_sq, charge, n_froz, active_space, name = row.values
#     structure_path = f"../experiments/{structure}"
#     ROCASCI, ROHF = ROHF_classical(structure_path,basis,eval(active_space),sym,spin_sq,charge,n_froz)
#     ROHF_e = ROHF.e_tot
#     ROCASCI_e = ROCASCI.e_tot

#     UCASCI, UHF = UHF_classical(structure_path,basis,eval(active_space),sym,spin_sq,charge,n_froz)
#     UHF_e = UHF.e_tot
#     UCASCI_e = UCASCI.e_tot    
#     if UHF_e == ROHF_e:
#         print(name,basis)
#         print(ROHF_e == UHF_e)
#         print(ROCASCI_e == UCASCI_e)
#         break
#     ref = pd.read_csv(f"diatomics/{basis}/{name}/Energy.csv").copy().drop(index=2)
#     ref.loc[ref['Method']=='HF','Energy'] = ROHF_e
#     ref.loc[ref['Method']=='CASCI','Energy'] = ROCASCI_e
#     ref.to_csv(f"diatomics/{basis}/{name}/ROHF_Energy.csv")

#     ref = pd.read_csv(f"diatomics/{basis}/{name}/Energy.csv").copy().drop(index=2)
#     ref.loc[ref['Method']=='HF','Energy'] = UHF_e
#     ref.loc[ref['Method']=='CASCI','Energy'] = UCASCI_e
#     ref.to_csv(f"diatomics/{basis}/{name}/UHF_Energy.csv")


# In[ ]:





# In[ ]:


energies = []
for _, row in h2ndf.iterrows():
    structure, basis, sym, spin_sq, charge, n_froz, active_space, size = row.values
    xyz = structure.split('/')[-1]
    print(structure, basis, sym, spin_sq, charge, n_froz, active_space)
    if size<=20:
        structure_path = f"../experiments/{structure}"
        CASCI, HF = ROHF_classical(structure_path,basis,eval(active_space),sym,spin_sq,charge,n_froz)
        HF_e = HF.e_tot
        CASCI_e = CASCI.e_tot         
        energies.append((xyz.replace(".xyz",""), basis, CASCI_e))


pd.DataFrame(energies, columns=["structure", "basis", "CASCI_energy"]).to_csv("H2n_casci_energies.csv", index=False)

