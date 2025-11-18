#!/usr/bin/env python
# coding: utf-8

# In[2]:


import pyscf
# import pyscf.cc
# import pyscf.mcscf
from pyscf import gto, scf, mcscf, cc
# from pyscf.shciscf import shci

import shutil
import matplotlib.pyplot as plt
import seaborn as sns
from glob import glob
from tqdm.notebook import tqdm
import pandas as pd
import os, sys, time
# !{sys.executable} -m pip install openpyxl
import numpy as np
import re


# In[3]:


# os.mkdir('nacenes')
# os.mkdir('hchains')
# os.mkdir('diatomics')


# In[ ]:





# In[4]:


def WriteFile(PathFile,Struct,StructurePath,BasisSet,Symmetry,Spin,Charge,ActiveSpace,NFroz,verbose=True):
    if Spin==0:
        file=f"""
import pyscf
# import pyscf.cc
# import pyscf.mcscf
from pyscf import gto, scf, mcscf, cc
from pyscf.shciscf import shci


import matplotlib.pyplot as plt
import seaborn as sns
from glob import glob
from tqdm import tqdm
import pandas as pd
import os, sys, time
import numpy as np
import re


t0 = time.time()
# Build molecule
mol = gto.Mole()
mol.build(
    atom='{StructurePath}',
    basis='{BasisSet}',
    symmetry='{Symmetry}',
    spin={Spin},
    charge={Charge}
)

# RHF
RHF = scf.RHF(mol)
RHF_energy = RHF.run().e_tot
# CCSD
ccsd = cc.CCSD(RHF, frozen={NFroz})
CCSD_energy = ccsd.run().e_tot  

NOrb = len({ActiveSpace})
NElec = int(sum(RHF.mo_occ[{ActiveSpace}]))

# CASCI

print(f"CAS({{NElec}},{{NOrb}})")
    
try:
    cas = mcscf.CASCI(RHF, NOrb, NElec)
    CASCI_energy = cas.run().e_tot
except MemoryError:
    CASCI_energy = None

#
# Multireference
#

mc = shci.SHCISCF(RHF, NOrb, NElec)

# mc.fcisolver.runtimeDir = "runtime"
mc.fcisolver.nroots = 1
mc.fcisolver.davidsonTol = 1e-5
mc.fcisolver.dE = 1e-10
# mc.fcisolver.scratchDirectory = "scratch"
mc.fcisolver.nPTiter = 0
mc.fcisolver.DoRDM = True

if not os.path.exists(mc.fcisolver.runtimeDir):
    os.mkdir(mc.fcisolver.runtimeDir)

if not os.path.exists(mc.fcisolver.scratchDirectory):
    os.mkdir(mc.fcisolver.scratchDirectory)    
mc.kernel()

SHCI_energy = mc.e_tot


print("Total Time:    ", time.time() - t0)
print(f"HF: {{RHF_energy:.6f}} Eh")
print(f"CCSD: {{CCSD_energy:.6f}} Eh")
try:
    print(f"CASCI: {{CASCI_energy:.6f}} Eh")
except TypeError: 
    print(f"CASCI: {{None}} Eh")
print(f"SHCI: {{SHCI_energy:.6f}} Eh")

# File cleanup
mc.fcisolver.cleanup_dice_files()
if not os.path.exists(mc.fcisolver.scratchDirectory):
    os.rmdir(mc.fcisolver.scratchDirectory)

if not os.path.exists(mc.fcisolver.runtimeDir):    
    os.rmdir(mc.fcisolver.runtimeDir)

EnergyDict = {{"Name":"{Struct.replace('.xyz','')}","Basis Set":"{BasisSet}","HF":RHF_energy,"CCSD":CCSD_energy,"CASCI":CASCI_energy,"SHCI":SHCI_energy}}

pd.DataFrame.from_dict(EnergyDict,orient="index").to_csv("Energy.csv")


"""
    else:
        file=f"""
import pyscf
# import pyscf.cc
# import pyscf.mcscf
from pyscf import gto, scf, mcscf, cc
from pyscf.shciscf import shci


import matplotlib.pyplot as plt
import seaborn as sns
from glob import glob
from tqdm import tqdm
import pandas as pd
import os, sys, time
import numpy as np
import re


t0 = time.time()
# Build molecule
mol = gto.Mole()
mol.build(
    atom='{StructurePath}',
    basis='{BasisSet}',
    symmetry='{Symmetry}',
    spin={Spin},
    charge={Charge}
)

# UHF
UHF = scf.UHF(mol)
UHF_energy = UHF.run().e_tot
# CCSD
ccsd = cc.UCCSD(UHF, frozen={NFroz})
CCSD_energy = ccsd.run().e_tot  

NOrb = len({ActiveSpace})
NElec = int(np.sum(UHF.mo_occ.T[{ActiveSpace}].T))

# CASCI

print(f"CAS({{NElec}},{{NOrb}})")
    
try:
    cas = mcscf.CASCI(UHF, NOrb, NElec)
    CASCI_energy = cas.run().e_tot
except MemoryError:
    CASCI_energy = None

#
# Multireference
#

mc = shci.SHCISCF(UHF, NOrb, NElec)

# mc.fcisolver.runtimeDir = "runtime"
mc.fcisolver.nroots = 1
mc.fcisolver.davidsonTol = 1e-5
mc.fcisolver.dE = 1e-10
# mc.fcisolver.scratchDirectory = "scratch"
mc.fcisolver.nPTiter = 0
mc.fcisolver.DoRDM = True

if not os.path.exists(mc.fcisolver.runtimeDir):
    os.mkdir(mc.fcisolver.runtimeDir)

if not os.path.exists(mc.fcisolver.scratchDirectory):
    os.mkdir(mc.fcisolver.scratchDirectory)    
mc.kernel()

SHCI_energy = mc.e_tot


print("Total Time:    ", time.time() - t0)
print(f"HF: {{UHF_energy:.6f}} Eh")
print(f"CCSD: {{CCSD_energy:.6f}} Eh")
try:
    print(f"CASCI: {{CASCI_energy:.6f}} Eh")
except TypeError: 
    print(f"CASCI: {{None}} Eh")
print(f"SHCI: {{SHCI_energy:.6f}} Eh")

# File cleanup
mc.fcisolver.cleanup_dice_files()
if not os.path.exists(mc.fcisolver.scratchDirectory):
    os.rmdir(mc.fcisolver.scratchDirectory)

if not os.path.exists(mc.fcisolver.runtimeDir):    
    os.rmdir(mc.fcisolver.runtimeDir)

EnergyDict = {{"Name":"{Struct.replace('.xyz','')}","Basis Set":"{BasisSet}","HF":UHF_energy,"CCSD":CCSD_energy,"CASCI":CASCI_energy,"SHCI":SHCI_energy}}

pd.DataFrame.from_dict(EnergyDict,orient="index").to_csv("Energy.csv")

"""    
    with open(PathFile,'w') as f:
        f.write(file)


# In[5]:


def str_to_range(s):
    # Match range(start, stop[, step])
    match = re.match(r'range\(([^)]+)\)', s.strip())
    if not match:
        raise ValueError(f"Invalid range string: {s}")
    
    # Split arguments by comma and convert to int
    parts = [int(x.strip()) for x in match.group(1).split(',')]
    return range(*parts)


# In[6]:


# dfNacenes = pd.read_excel("../experiments/nacenes_parameters.xlsx",index_col=0)
# dfHchains = pd.read_excel('../experiments/h2n_parameters.xlsx',index_col=0)
dfDiatomics = pd.read_excel('../experiments/updated_diatomics_parameters.xlsx',index_col=0)


# In[ ]:





# In[7]:


energies = []

for row in dfDiatomics.itertuples(index=False):
    structure_dict = row._asdict()
    
    Struct = os.path.basename(structure_dict['structure'])
    Name=Struct.replace('.xyz','')
    
    BasisSet=structure_dict['basis']
    Symmetry=structure_dict['sym']
    Spin=structure_dict['spin_sq']
    Charge=structure_dict['charge']
    
    NFroz=structure_dict['n_froz']
    active_space = str_to_range(structure_dict['active_space'])
    
    StructPath = os.path.join(os.path.dirname(os.getcwd()),"experiments/molecules/diatomics/",Struct)
    BasisPath = os.path.join('./diatomics/',BasisSet)
    StructurePath = os.path.join(BasisPath,Name)
    PathFile = os.path.join(StructurePath,'input.py')
    print(Spin)
    print(Name)
    print(BasisPath)
    print(StructurePath)
    print(PathFile)
    print(active_space)
    if os.path.exists(BasisPath) == False:
        os.mkdir(BasisPath)

    if os.path.exists(StructurePath) == False:
        os.mkdir(StructurePath)
        
    if os.path.exists(StructurePath):
        # energies.append((Struct.replace('.xyz',''),BasisSet,RunClassical(StructPath,BasisSet,Symmetry,Spin,Charge,active_space,NFroz,verbose=True)))
        
        WriteFile(PathFile,Struct,StructPath,BasisSet,Symmetry,Spin,Charge,active_space,NFroz,verbose=True)


# In[25]:
