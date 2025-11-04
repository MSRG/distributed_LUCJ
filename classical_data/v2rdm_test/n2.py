#! cc-pvdz N2 (6,6) active space Test DQG
import psi4
import os
import sys
sys.path.insert(0, '../..')
import hilbert
import numpy as np
import pandas as pd




data = []
for r in np.linspace(0.1,4,50):
    print(f"Radius {r} $\AA$") 
    n2 = psi4.geometry(f"""
    0 1
    N 0 0 0
    N 0 0 {r}
    """)

   
#   psi4.core.be_quiet()
    psi4.set_options({
        'basis':'sto-3g',
        'scf_type':'df',
        'mcscf__restricted_docc':[ 2, 0, 0, 0, 0, 2, 0, 0 ],
        'mcscf__active':[ 1, 0, 1, 1, 0, 1, 1, 1 ],
        'mcscf__maxiter':500,
        'detci__restricted_docc':[ 0, 0, 0, 0, 0, 0, 0, 0 ],
        'detci__active':[ 3, 0, 1, 1, 0, 3, 1, 1 ],
        'detci__FCI': True,
        'hilbert__maxiter':500,
        'hilbert__orbopt_maxiter':20,
        'hilbert__positivity':'dqg'})
                                 
    psi4.activate(n2)


    
    
    # be sure to save three-index integrals after scf
    psi4.core.set_local_option('SCF', 'DF_INTS_IO', 'SAVE')
    
    # get scf wfn
    scf_energy,ref_wfn = psi4.energy('scf',return_wfn=True)
    print(f"SCF: {scf_energy:.6f} a.u.")

    # get scf wfn
    mcscf_energy = psi4.energy('casscf',ref_wfn=ref_wfn,return_wfn=False)
    print(f"CASSCF: {mcscf_energy:.6f} a.u.")
    fci_energy = psi4.energy('fci',ref_wfn=ref_wfn,return_wfn=False)
    print(f"FCI: {fci_energy:.6f} a.u.")
    
    # grab options object
    options = psi4.core.get_options()
    options.set_current_module('HILBERT')
    
    # evaluate v2RDM-DOCI energy
    v2rdm = hilbert.v2RDMHelper(ref_wfn,options)
    current_energy = v2rdm.compute_energy()
    print(f"v2RDM: {current_energy:.6f} a.u.")
    data.append((r,scf_energy,fci_energy,mcscf_energy,current_energy)) 

df = pd.DataFrame(data,columns=['radius','HF','FCI','CASSCF','v2RDM-CASSCF'])

df.to_excel('n2_pec.xlsx')

