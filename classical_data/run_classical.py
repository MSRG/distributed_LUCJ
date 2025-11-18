#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import sys
# !{sys.executable} -m pip install cupy
import pyscf
import pyscf.cc
import pyscf.mcscf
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
from tqdm import tqdm


# In[ ]:


# Pull from .pyscf_conf.py
from pyscf import __config__
print(getattr(__config__, 'MAX_MEMORY'))


# In[ ]:


diatomic_df = pd.read_excel("../experiments/updated_diatomics_parameters.xlsx",index_col=0)

data = []
for structure, basis, sym, spin_sq, charge, n_froz, active_space in tqdm(diatomic_df.sort_values(by=['basis']).drop(columns=['S']).to_numpy()):
        print(structure, basis, sym, spin_sq, charge, n_froz, active_space)
        start, end = map(int, re.findall(r'\d+', active_space))
        active_space=range(start, end)
        # Specify molecule properties
        name = os.path.basename(structure).replace('.xyz','')

        # Build N2 molecule
        mol = pyscf.gto.Mole()
        mol.build(
            atom=os.path.join("../experiments/molecules/diatomics",f"{name}.xyz"),
            basis=basis,
            # symmetry=sym,
            spin=spin_sq,
            charge=charge
        )
        if spin_sq==0:
            scf = pyscf.scf.RHF(mol).run()
        else:
            scf = pyscf.scf.UHF(mol).run()
        n_electrons = int(np.sum(scf.mo_occ))
        num_orbitals = scf.mo_occ.shape[-1]
        # Get molecular integrals
        print(f"({n_electrons}e,{num_orbitals}o)")
        print(scf.mo_occ)
        cas = pyscf.fci.FCI(scf)

        # Compute exact energy
        exact_energy = cas.run().e_tot
        # print(name,basis,(n_electrons,num_orbitals))
        data.append((name,basis,exact_energy))
        # break
    # savediadf = pd.DataFrame(data,columns=['Molecule','Basis','Energy'])
    # savediadf.to_excel('diatomic_CASCI_Energies.xlsx')    


# In[ ]:


np.prod(cas.ci.shape)


# In[ ]:


exact_energy


# In[ ]:


savediadf = pd.DataFrame(data,columns=['Molecule','Basis','Energy'])
# savediadf.to_excel('diatomic_FCI_STO-3G_Energies.xlsx')   
savediadf.to_excel('diatomic_FCI_Energies.xlsx')   

