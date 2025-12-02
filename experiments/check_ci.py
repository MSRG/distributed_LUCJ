#!/usr/bin/env python
# coding: utf-8



# Imports and initializes the ExperimentManager for different databases
import pandas as pd
import numpy as np
import json
import pyscf
import pyscf.cc
import pyscf.mcscf
from pyscf.tools import molden
from math import comb
from dlucj.generallucj import LUCJ
from glob import glob

import os
import seaborn as sns
import matplotlib.pyplot as plt
from itertools import product
from math import comb

from qiskit import QuantumCircuit, QuantumRegister, qpy
from qiskit.primitives import StatevectorSampler, BitArray
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.quantum_info import SparsePauliOp
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit.visualization import plot_coupling_map, plot_circuit_layout

from qiskit_aer import AerSimulator

from qiskit_addon_sqd.counts import counts_to_arrays, bit_array_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion,SCIResult,diagonalize_fermionic_hamiltonian,solve_sci_batch
from qiskit_addon_sqd.subsampling import postselect_and_subsample

from functools import partial




data  = ['structure','basis','sym','spin_sq','charge','n_froz','active_space']
diatomic_params = pd.read_excel("updated_diatomics_parameters.xlsx",index_col=0)
refDF = pd.read_excel("../classical_data/diatomics/energies.xlsx",index_col=0)




rowdict = diatomic_params[(diatomic_params['name']=="CC")&(diatomic_params['basis']=="STO-3G")].iloc[0].to_dict()
structure = str(rowdict['structure'])
basis = str(rowdict['basis'])
sym = str(rowdict['sym'])
spin_sq = int(rowdict['spin_sq'])
charge = int(rowdict['charge'])
n_froz  = int(rowdict['n_froz'])
active_space = eval(rowdict['active_space'])
name = os.path.basename(structure).replace(".xyz","")
spin = spin_sq / 2




if spin_sq==0:
    open_shell = False
else:
    open_shell = True




for i in [0,1,2,3] :
    mol = pyscf.gto.Mole()
    try:
        mol.build(
            atom=structure,
            basis=basis,
            symmetry=sym,
            spin=i,
            charge=charge
        )
        mol.verbose = 0

        if open_shell:
            scf = pyscf.scf.UHF(mol).run()
        else:
            scf = pyscf.scf.RHF(mol).run()

        print(i+1,scf.e_tot)
    except RuntimeError as e:
        print(f"2S={i} is impossible with this charge.\n{e}")




mol = pyscf.gto.Mole()
mol.build(
    atom=structure,
    basis=basis,
    symmetry=sym,
    spin=spin_sq,
    charge=charge
)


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
cas_e = cas.e_tot
if active_space is None:
    active_space = list(range(cas.ncore,cas.ncore+cas.ncas))
    active_space = active_space
else:
    active_space = active_space


mo = cas.sort_mo(active_space, base=0)
hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals)        





# Get CCSD t2 amplitudes for initializing the ansatz
if open_shell:
    try:
        ccsd = pyscf.cc.UCCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).run()
    except np.linalg.LinAlgError:
        print("DIIS failed, retrying with DIIS disabled.")
        ccsd = pyscf.cc.UCCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).set(diis=False).run()                    
else:
    try:
        ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).run()
    except np.linalg.LinAlgError:
        print("DIIS failed, retrying with DIIS disabled.")
        ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).set(diis=False).run()


# P.S. for reproducibility you can easily regenerate the amplitudes using the FCIDUMP data...
t1 = ccsd.t1
t2 = ccsd.t2


# cas = pyscf.mcscf.UCASCI(scf, num_orbitals, n_electrons).run()
# cas_e = cas.e_tot




fci_e = pyscf.fci.FCI(scf).run().e_tot




exact_N = comb(mol.nao, mol.nelec[0])*comb(mol.nao, mol.nelec[1])
active_N = comb(num_orbitals, num_elec_a)*comb(num_orbitals, num_elec_b)







# α and β determinants
orb_range = range(num_orbitals)
astrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_a)
bstrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_b)




active_N == astrs.size * bstrs.size




from qiskit_addon_dice_solver import solve_sci, solve_hci, solve_fermion
for i in [0,1,2,3] :
    try:
        if os.path.exists(f"./2S{i}") is False:
            os.mkdir(f"./2S{i}")
        localspin = i/2
        print(f"S={localspin} 2S={i} total_spin={localspin*(localspin+1)}")
        SCIResult = solve_hci(ci_strs=(astrs,bstrs), hcore=hcore, eri=eri, norb=num_orbitals, nelec=(num_elec_a,num_elec_b), spin_sq=localspin*(localspin+1),temp_dir=f"./2S{i}",clean_temp_dir=False,mpirun_options= ["-np", "8"])


        dice_sci_e = SCIResult[0] + nuclear_repulsion_energy
        print(i,dice_sci_e - fci_e)

    except RuntimeError as e:
        print(f"2S={i} is impossible with this charge.\n{e}")


