#!/usr/bin/env python
# coding: utf-8

# In[12]:


import sys
# !{sys.executable} -m pip install cupy
import pyscf
import pyscf.cc
import pyscf.mcscf
import ffsim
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
from tqdm.notebook import tqdm


# In[2]:


# Pull from .pyscf_conf.py
from pyscf import __config__
print(getattr(__config__, 'MAX_MEMORY'))


# In[3]:


# diatomic_df = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)

# data = []
# for structure, basis, sym, spin_sq, charge, n_froz, active_space in diatomic_df.sort_values(by=['basis']).drop(columns=['S']).to_numpy():
#     print(structure, basis, sym, spin_sq, charge, n_froz, active_space)
#     start, end = map(int, re.findall(r'\d+', active_space))
#     print(start, end)    
#     print(active_space.removeprefix('range'))
#     active_space=range(start, end)
#     # Specify molecule properties
#     name = os.path.basename(structure).replace('.xyz','')
    
#     # Build N2 molecule
#     mol = pyscf.gto.Mole()
#     mol.build(
#         atom=structure,
#         basis=basis,
#         symmetry=sym,
#         spin=spin_sq,
#         charge=charge
#     )
    
#     scf = pyscf.scf.RHF(mol).run()
#     n_electrons = int(sum(scf.mo_occ[active_space]))
#     num_orbitals = len(active_space)
#     # Get molecular integrals

#     cas = pyscf.mcscf.CASCI(scf, num_orbitals,n_electrons)
    
#     # Compute exact energy
#     exact_energy = cas.run().e_tot
#     print(name,basis,(n_electrons,num_orbitals))
#     data.append((name,basis,exact_energy))

# savediadf = pd.DataFrame(data,columns=['Molecule','Basis','Energy'])
# savediadf.to_excel('diatomic_CASCI_Energies.xlsx')    


# In[4]:


# df = pd.read_excel("casci_h2n_parameters.xlsx").drop(columns='CASCI')
# df['name'] = [int(os.path.basename(i).replace('.xyz','').replace('H','')) for i in df['structure']]

# data = []
# for structure, basis, sym, spin_sq, charge, n_froz, active_space in df.sort_values(by=['name','basis']).drop(columns='name').to_numpy():

#     start, end = map(int, re.findall(r'\d+', active_space))
#     print(start, end)    
#     if end<18:
#         print(active_space.removeprefix('range'))
#         active_space=range(start, end)
#         # Specify molecule properties
#         name = os.path.basename(structure).replace('.xyz','')
#         open_shell = False
#         spin_sq = 0
        
#         # Build N2 molecule
#         mol = pyscf.gto.Mole()
#         mol.build(
#             atom=structure,
#             basis=basis,
#             symmetry=sym,
#             spin=spin_sq,
#             charge=charge
#         )
        
#         scf = pyscf.scf.RHF(mol).run()
#         n_electrons = int(sum(scf.mo_occ[active_space]))
#         num_orbitals = len(active_space)
#         # Get molecular integrals
    
#         cas = pyscf.mcscf.CASCI(scf, num_orbitals,n_electrons)
        
#         print(name,basis,(n_electrons,num_orbitals))
        
#         # Compute exact energy
#         exact_energy = cas.run().e_tot
#     else:
#         exact_energy = np.nan
    
#     data.append((name,basis,exact_energy))

# saveH2ndf = pd.DataFrame(data,columns=['Molecule','Basis','Energy'])
# saveH2ndf.to_excel('Hchains_CASCI_Energies.xlsx')        


# In[5]:


# sns.barplot(saveH2ndf,x='Molecule',hue='Basis',y='Energy')


# In[19]:


basis_sets = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']
data = []
for basis in basis_sets:
    for i in glob('molecules/n_acenes/*xyz'):
        name = os.path.basename(i).replace('.xyz','')
        with open(i,'r') as f:
            lines = f.read()
        cntcarbon = 1+(lines.count('C')-6)//4
        active_space = {'Ag':0,'B1g':0,'B2g':cntcarbon,'B3g':cntcarbon+1,'Au':cntcarbon,'B1u':cntcarbon+1,'B2u':0,'B3u':0}
        num_orbitals = sum(active_space.values())
        n_electrons = num_orbitals
        if num_orbitals<18:
            print(i)
            print(sum(active_space.values()))
            
            
        #     name = os.path.basename(structure).replace('.xyz','')
        #     open_shell = False
        #     spin_sq = 0
            
        
            mol = pyscf.gto.Mole()
            mol.build(
                atom=i,
                basis=basis,
                symmetry="D2h",
                spin=0,
                charge=0
            )
            
            getattr(__config__, 'MAX_MEMORY')
            scf = pyscf.scf.RHF(mol).run()
            print(scf.mo_occ[scf.mo_energy<0])
               
            cas = pyscf.mcscf.CASCI(scf, num_orbitals,n_electrons)
            
            print(name,basis,(n_electrons,num_orbitals))
            
        #     # Compute exact energy
            exact_energy = cas.run().e_tot
        else:
            exact_energy = np.nan
        
        data.append((name,basis,exact_energy))    
        # for j in lines:
        #     print(j.split())


# In[21]:


savenacenedf = pd.DataFrame(data,columns=['Molecule','Basis','Energy'])
savenacenedf.to_excel('nacenes_CASCI_Energies.xlsx')     


# In[22]:


sns.barplot(savenacenedf,x='Molecule',hue='Basis',y='Energy')


# In[ ]:


# Specify molecule properties
open_shell = False
spin_sq = 0

# Build N2 molecule
mol = pyscf.gto.Mole()
mol.build(
    atom='./molecules/misc/benzene.xyz',
    basis="sto-6g",
    symmetry="C2v",
    spin=0,
    charge=0
)



# Get molecular integrals
scf = pyscf.scf.RHF(mol).run()
cas = pyscf.mcscf.CASCI(scf, 6,6)

# Compute exact energy
exact_energy = cas.run().e_tot


# In[ ]:


exact_energy


# In[ ]:


# file = 'h2n_parameters.xlsx'
# file = 'updated_diatomics_parameters.xlsx'
file = 'misc_parameters.xlsx'
df = pd.read_excel(file, index_col=0)

max_memory = 1000 #MB

test = {('H2', 'STO-3G'),
        ('H2', 'cc-pVDZ'),
        ('H2', 'cc-pVTZ'),
        ('H2', 'cc-pVQZ'),
        ('benzene', 'STO-6G'),
        ('benzene', 'cc-pVDZ'),
        ('benzene', 'cc-pVTZ'),
        ('NN', 'STO-6G'),
        ('NN', 'cc-pVDZ'),
        ('NN', 'cc-pVTZ')}

casci_energy = []
for i, row in df.iterrows():
    try:
        name = re.findall(r'\/\w+\/(.+)\.', row['structure'])[0]
        basis = row['basis']
        
        if (name, basis) not in test:
            print(f"Skipping {name} ({basis})")
            
        else:
            print(f"Processing {name} ({basis})")

            mol = pyscf.gto.Mole()
            
            mol.build(
                atom = f"./{row['structure']}",
                basis = row['basis'],
                symmetry = row['sym'],
                spin = row['spin_sq'],
                charge = row['charge'],
                max_memory = max_memory)
            
            active_space = [int(x) for x in re.findall(r'\d+', row['active_space'])]
            active_space_rng = range(active_space[0], active_space[1])
            
            n_orb = len(active_space_rng)
            # n_elec = mol.tot_electrons() - 2*row['n_froz']
            if row['charge'] != 0:
                scf = pyscf.scf.UHF(mol).run()
                n_elec = int(sum(scf.mo_occ[0][active_space_rng])) + int(sum(scf.mo_occ[1][active_space_rng]))
            
            else:
                scf = pyscf.scf.RHF(mol).run()
                n_elec = int(sum(scf.mo_occ[active_space_rng]))
            
            
            cas = pyscf.mcscf.CASCI(scf, n_orb, n_elec)
            cas.frozen = row['n_froz']
            
            casci = cas.run().e_tot
            casci_energy.append(casci)
            
            new_row = { 'molecule' : name,
                        'basis' : row['basis'],
                        'casci' : casci,}
            
            df_save = pd.read_excel('casci.xlsx')
            print(df_save)
            df_save.loc[len(df_save)] = new_row
            df_save.to_excel('casci.xlsx', index=False)
            
    except Exception as e:
        print(f"Error processing {row['structure']}: {e}")
        casci_energy.append(np.nan)
        
# df['CASCI'] = casci_energy
# print(df.head())

# df.to_excel(f'casci_{file}', index=False)


# In[ ]:


# # Specify molecule properties
# open_shell = False
# spin_sq = 0

# # Build N2 molecule
# mol = pyscf.gto.Mole()
# mol.build(
#     atom='./molecules/misc/benzene.xyz',
#     basis="STO-6G",
#     symmetry="C1",
#     spin=0,
#     charge=0
# )



# # Get molecular integrals
# scf = pyscf.scf.RHF(mol).run()
# cas = pyscf.mcscf.CASSCF(scf, 6,6)

# # Compute exact energy
# exact_energy = cas.run().e_tot


# In[ ]:


exact_energy


# In[ ]:


cas.ncore,cas.ncas


# In[ ]:


res_df = pd.read_excel('results/SingleQPU/other/benzene_results.xlsx')



# In[ ]:


res_df


# In[ ]:


histories = np.array([[[float(j.strip()) for j in i.strip(' [,]').split(',')] for i in k.split('],')] for k in res_df['e_hist']])


# In[ ]:


histories.shape


# In[ ]:


histories


# In[ ]:


exact_energy


# In[ ]:


from run_experiments import plot_results


# In[ ]:


plot_results(None,classical=exact_energy,res=True)


# In[ ]:




