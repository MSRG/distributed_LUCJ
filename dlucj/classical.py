import os
import pandas as pd
import pyscf
import pyscf.cc
import pyscf.mcscf
import ffsim
try:
    from qiskit_addon_dice_solver import solve_sci
except ModuleNotFoundError as e:
    print(f'{e} not found Using PySCF')
    from qiskit_addon_sqd.fermion import solve_sci



def run_classical(structure,
                  basis,
                  active_space,
                  sym,
                  spin_sq,
                  charge,
                  n_froz,
                  n_jobs = None
                  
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
    if n_jobs is None:
        SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin)
    else:        
        try:
            SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin,temp_dir='./',clean_temp_dir=True,mpirun_options= ["-quiet", "-np", f"{n_jobs}"])
        except TypeError as e:
            print(f"Error {e}\nRemoving Dice mpirun options")
            SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin)
    
    dice_sci_e = SCIResult.energy + nuclear_repulsion_energy
    
    name = os.path.basename(structure).replace(".xyz","")
    datadf = pd.DataFrame.from_dict({"HF":scf.e_tot,"CASCI":cas.e_tot,"SCI":dice_sci_e},orient='index').reset_index().rename(columns={"index":"Method",0:"Energy"})
    
    datadf["Name"] = name
    datadf['Basis Set'] = basis
    return datadf
