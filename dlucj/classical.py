import numpy as np
import os
import shutil
import pandas as pd
import pyscf
# import pyscf.cc
# import pyscf.mcscf
from pyscf import gto, scf, mcscf, cc
from pyscf.shciscf import shci
try:
    from qiskit_addon_dice_solver import solve_sci
except ModuleNotFoundError as e:
    print(f'{e} not found Using PySCF')
    from qiskit_addon_sqd.fermion import solve_sci



def run_classical(StructurePath,
        BasisSet,
        ActiveSpace,
        Symmetry,
        Spin,
        Charge,
        NFroz,
        n_jobs=None):
    
    # Build molecule
    mol = gto.Mole()
    mol.build(
        atom=StructurePath,
        basis=BasisSet,
        symmetry=Symmetry,
        spin=Spin,
        charge=Charge
    )
    
    NOrb = len(ActiveSpace)
    
    if Spin==0:
        # RHF
        RHF = scf.RHF(mol)
        scf_energy = RHF.run().e_tot
        NElec = int(sum(RHF.mo_occ[ActiveSpace]))
        try:
            cas = mcscf.CASCI(RHF, NOrb, NElec)
            CASCI_energy = cas.run().e_tot
        except MemoryError:
            CASCI_energy = None
        #
        # Multireference
        #
        
        mc = shci.SHCISCF(RHF, NOrb, NElec)        
    else:
        # UHF
        UHF = scf.UHF(mol)
        scf_energy = UHF.run().e_tot   
        NElec = int(np.sum(UHF.mo_occ.T[ActiveSpace].T))
        try:
            cas = mcscf.CASCI(UHF, NOrb, NElec)
            CASCI_energy = cas.run().e_tot
        except MemoryError:
            CASCI_energy = None    
        mc = shci.SHCISCF(UHF, NOrb, NElec)
    
    
    # CASCI
    print(f"CAS({NElec},{NOrb})")
        
    
    #mc.fcisolver.runtimeDir = "runtime"
    mc.fcisolver.nroots = 1
    mc.fcisolver.davidsonTol = 1e-5
    mc.fcisolver.dE = 1e-10
    if n_jobs is not None:
        mc.fcisolver.mpiprefix = f"mpirun -np {n_jobs}"
    mc.fcisolver.scratchDirectory = "scratch"
    mc.fcisolver.epsilon1 = 1e-5
    mc.fcisolver.epsilon2 = 1e-5
    mc.fcisolver.sweep_iter = [0, 3]
    mc.fcisolver.sweep_epsilon = [1.0e-4, 1.0e-5]
    
    if not os.path.exists(mc.fcisolver.runtimeDir):
        os.mkdir(mc.fcisolver.runtimeDir)
    
    if not os.path.exists(mc.fcisolver.scratchDirectory):
        os.mkdir(mc.fcisolver.scratchDirectory)    
    mc.kernel()
    
    SHCI_energy = mc.e_tot
    
    
    print(f"HF: {scf_energy:.6f} Eh")
    try:
        print(f"CASCI: {CASCI_energy:.6f} Eh")
    except TypeError: 
        print(f"CASCI: {None} Eh")
    print(f"SHCI: {SHCI_energy:.6f} Eh")
    
    # File cleanup
    mc.fcisolver.cleanup_dice_files()
    if os.path.exists(mc.fcisolver.scratchDirectory):
        shutil.rmtree(mc.fcisolver.scratchDirectory)
    print(mc.fcisolver.runtimeDir) 
#   if os.path.exists(mc.fcisolver.runtimeDir):    
#       shutil.rmtree(mc.fcisolver.runtimeDir)
    
    
    datadf = pd.DataFrame.from_dict({"HF":scf_energy,"CASCI":CASCI_energy,"SHCI":SHCI_energy},orient='index').reset_index().rename(columns={"index":"Method",0:"Energy"})
    datadf["Name"] = os.path.basename(StructurePath).replace('.xyz','')
    datadf['Basis Set'] = BasisSet
    return datadf
