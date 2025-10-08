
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
    atom='/home/ubuntu/distributed_LUCJ/experiments/molecules/n_acenes/naphthalene.xyz',
    basis='cc-pVQZ',
    symmetry='D2h',
    spin=0,
    charge=0
)

# RHF
RHF = scf.RHF(mol)
RHF_energy = RHF.run().e_tot
# CCSD
ccsd = cc.CCSD(RHF, frozen=29)
CCSD_energy = ccsd.run().e_tot  

NOrb = len(range(29, 39))
NElec = int(sum(RHF.mo_occ[range(29, 39)]))

# CASCI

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


print("Total Time:    ", time.time() - t0)
print(f"HF: {RHF_energy:.6f} Eh")
print(f"CCSD: {CCSD_energy:.6f} Eh")
try:
    print(f"CASCI: {CASCI_energy:.6f} Eh")
except TypeError: 
    print(f"CASCI: {None} Eh")
print(f"SHCI: {SHCI_energy:.6f} Eh")

# File cleanup
mc.fcisolver.cleanup_dice_files()
if not os.path.exists(mc.fcisolver.scratchDirectory):
    os.rmdir(mc.fcisolver.scratchDirectory)

if not os.path.exists(mc.fcisolver.runtimeDir):    
    os.rmdir(mc.fcisolver.runtimeDir)

EnergyDict = {"Name":"naphthalene","Basis Set":"cc-pVQZ","HF":RHF_energy,"CCSD":CCSD_energy,"CASCI":CASCI_energy,"SHCI":SHCI_energy}

pd.DataFrame.from_dict(EnergyDict,orient="index").to_csv("Energy.csv")


