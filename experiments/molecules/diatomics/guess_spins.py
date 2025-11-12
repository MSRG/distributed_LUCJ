from mendeleev.fetch import fetch_table
import psi4
from mendeleev import element
from glob import glob
import pandas as pd
from psi4.driver import ValidationError
from glob import glob
import psi4
gs_data = []
for xyz_file in glob("*xyz"):
    
    with open(xyz_file) as f:
        lines = [line.strip() for line in f.readlines() if line.strip()]
    
    # Take only the last two lines if file has extra info
    atom_lines = lines[-2:]
    multicheck = []
    for mult in range(1, 4):  # multiplicities 1, 2, 3
        geom_str = f"0 {mult}\n" + "\n".join(atom_lines)
        psi4.core.set_num_threads(12)   
        psi4.set_memory("50GB")
        psi4.core.be_quiet()
        psi4.set_options({
            'reference': 'rohf',
            'd_convergence':   1e-10,
            'MAXITER':         1000,
            'r_convergence':   1e-5,
            'e_convergence':   1e-4,
            'freeze_core': True
        })
        try:
            geom = psi4.geometry(geom_str)
            scf_e, scf_wfn = psi4.energy('scf/sto-3g', return_wfn=True)
            n_frozen = scf_wfn.nfrzc()
            num_orbitals = scf_wfn.nmo()-n_frozen
            n_electrons = (scf_wfn.nalpha()+scf_wfn.nbeta()) - 2*n_frozen
            unpaired = scf_wfn.nalpha()-scf_wfn.nbeta()
            
            multicheck.append((mult,n_frozen,n_electrons,num_orbitals , unpaired,f"range({n_frozen},{num_orbitals})", scf_e,xyz_file.replace(".xyz","")))
        except Exception as e:
            continue
            # print(f"{mult} is an invalid spin multiplicity")
    
    df_tmp = pd.DataFrame(multicheck,columns=["multiplicity",'n_frozen','n_electrons','num_orbitals','unpaired',"active_space",'scf_e','name'])
    
    
    gs_data.append(df_tmp.iloc[df_tmp['scf_e'].idxmin()].to_frame().T.set_index("name").drop(columns=['scf_e']))

pd.concat(gs_data).to_excel("diatomic_scf_guess.xlsx")
