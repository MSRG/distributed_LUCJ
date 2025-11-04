import pandas as pd
import seaborn as sns
import matplotlib as plt
import numpy as np

#! cc-pvdz N2 (6,6) active space Test DQG
import psi4
import os
import sys
sys.path.insert(0, '../..')
import hilbert
import numpy as np
import pandas as pd

print(f"Radius {1.2} $\AA$") 
n2 = psi4.geometry(f"""
0 1
N 0 0 0
N 0 0 1.2
""")
psi4.set_output_file("n2_output.dat", True)
psi4.core.set_num_threads(12)   
psi4.set_memory("50GB")
#psi4.core.be_quiet()


psi4.set_options({
  'basis':           'cc-pvdz',
  'scf_type':        'df',
  'd_convergence':   1e-10,
  'maxiter':         500,
  'r_convergence':   1e-5,
  'e_convergence':   1e-4,
})
psi4.set_module_options('mcscf', {
  'restricted_docc': [ 1, 0, 0, 0, 0, 1, 0, 0 ],
  'active':          [ 2, 0, 1, 1, 0, 2, 1, 1 ],
})
#psi4.set_module_options('hilbert', {
#  'positivity':      'dqg',
#  'maxiter':         20000,
#  'restricted_docc': [ 0, 0, 0, 0, 0, 0, 0, 0 ],
#  'active':          [ 3, 0, 1, 1, 0, 3, 1, 1 ],
#})

psi4.activate(n2)


# be sure to save three-index integrals after scf
psi4.core.set_local_option('SCF', 'DF_INTS_IO', 'SAVE')

# get scf wfn
scf_energy,ref_wfn = psi4.energy('scf',return_wfn=True)
print(f"SCF: {scf_energy:.6f} a.u")



# get scf wfn
mcscf_energy,mcscf_wfn = psi4.energy('casscf',ref_wfn=ref_wfn,return_wfn=True)
print(f"CASSCF: {mcscf_energy:.6f} a.u.")


## evaluate v2RDM-DOCI energy
## grab options object
#options.set_current_module('HILBERT')
#
## evaluate v2RDM-DOCI energy
#v2rdm = hilbert.v2RDMHelper(ref_wfn,options)
#current_energy = v2rdm.compute_energy()
#print(f"v2RDM: {current_energy:.6f} a.u.")
