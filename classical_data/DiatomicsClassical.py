#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import pyscf
# import pyscf.cc
# import pyscf.mcscf
from pyscf import gto, scf, mcscf, cc
from pyscf.shciscf import shci


import matplotlib.pyplot as plt
import seaborn as sns
from glob import glob
from tqdm.notebook import tqdm
import pandas as pd
import os, sys, time
# !{sys.executable} -m pip install openpyxl
import numpy as np
import re


# In[ ]:


def RunClassical(StructurePath,BasisSet,Symmetry,Spin,Charge,ActiveSpace,NFroz,verbose=True):
    """
    parameters
    ----------
    StructurePath: str
        Path to XYZ structure
    
    BasisSet: str
        Specify basis set

    Symmetry: str
        Molecular point group (e.g., D2h, C2v, Cs)

    Spin: int
        Number of unpaired electrons 2S

    Charge:
        Charge of the system

    ActiveSpace: range
        Range over the active spatial orbitals

    
    NFroz:
        Number of frozen orbitals

    returns
    -------
    EnergyDict: dict
        Dictionary containing energies (keys: HF, CCSD, CASCI, SHCI)
    
    """
    t0 = time.time()
    # Build N2 molecule
    mol = gto.Mole()
    mol.build(
        atom=StructurePath,
        basis=BasisSet,
        symmetry=Symmetry,
        spin=Spin,
        charge=Charge
    )
    
    # RHF
    RHF = scf.RHF(mol)
    RHF_energy = RHF.run().e_tot
    # CCSD
    ccsd = cc.CCSD(RHF, frozen=NFroz)
    CCSD_energy = ccsd.run().e_tot  

    NOrb = len(ActiveSpace)
    NElec = int(sum(RHF.mo_occ[ActiveSpace]))
    
    # CASCI
    if verbose:
        print(f"CAS({NElec},{NOrb})")
        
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

    if verbose:
        print("Total Time:    ", time.time() - t0)
        print(f"HF: {RHF_energy:.6f} Eh")
        print(f"CCSD: {CCSD_energy:.6f} Eh")
        try:
            print(f"CASCI: {CASCI_energy:.6f} Eh")
        except TypeError: 
            print(f"CASCI: {None} Eh")
        print(f"SHCI: {SHCI_energy:.6f} Eh\n")
    
    # File cleanup
    mc.fcisolver.cleanup_dice_files()
    if not os.path.exists(mc.fcisolver.scratchDirectory):
        os.rmdir(mc.fcisolver.scratchDirectory)
    
    if not os.path.exists(mc.fcisolver.runtimeDir):    
        os.rmdir(mc.fcisolver.runtimeDir)

    EnergyDict = {"HF":RHF_energy,"CCSD":CCSD_energy,"CASCI":CASCI_energy,"SHCI":SHCI_energy}
    return EnergyDict


# In[ ]:





# In[ ]:


# dfNacenes = pd.read_excel("../experiments/nacenes_parameters.xlsx",index_col=0)
# dfHchains = pd.read_excel('../experiments/h2n_parameters.xlsx',index_col=0)
dfDiatomics = pd.read_excel('../experiments/updated_diatomics_parameters.xlsx',index_col=0)


# In[ ]:


print(f"Iterations: {4*dfDiatomics['structure'].nunique()}")
print(f"Number of basis sets: {4}")
print(f"Number of structures: {dfDiatomics['structure'].nunique()}")


# In[ ]:





# In[ ]:


def str_to_range(s):
    # Match range(start, stop[, step])
    match = re.match(r'range\(([^)]+)\)', s.strip())
    if not match:
        raise ValueError(f"Invalid range string: {s}")
    
    # Split arguments by comma and convert to int
    parts = [int(x.strip()) for x in match.group(1).split(',')]
    return range(*parts)


# In[ ]:


energies = []

for row in dfDiatomics.itertuples(index=False):
    structure_dict = row._asdict()
    print(structure_dict)
    Struct = os.path.basename(structure_dict['structure'])
    BasisSet=structure_dict['basis'],
    Symmetry=structure_dict['sym']
    Spin=structure_dict['spin_sq']
    Charge=structure_dict['charge']
    NFroz=structure_dict['n_froz']
    active_space = str_to_range(Checkdict['active_space'])
    StructPath = os.path.join("../experiments/molecules/diatomics",Struct)
    print(StructPath,BasisSet,Symmetry,Spin,Charge,NElec,NOrb,NFroz)
    if os.path.exists(StructPath):
        energies.append((Struct.replace('.xyz',''),BasisSet,RunClassical(StructPath,BasisSet,Symmetry,Spin,Charge,active_space,NFroz,verbose=True)))
        


# In[ ]:


energies


# In[ ]:


concatDF = []
for i in energies:
    energyDF = pd.DataFrame.from_dict(i[2],orient='index').reset_index().rename(columns={"index":'Method',0:'Energy'})
    methodDF = pd.concat([pd.DataFrame(i[0:2],index=['Structure','Basis Set']).T]*len(energyDF))
    methodDF.index = energyDF.index
    concatDF.append(pd.concat([methodDF,energyDF],axis=1))

concatDF = pd.concat(concatDF)
concatDF.to_csv('diatomic_energies.csv')


# In[ ]:




