#! cc-pvdz N2 (6,6) active space Test DQG
import psi4
import os
import sys
sys.path.insert(0, '..')
import hilbert

n2 = psi4.geometry("""
0 1
n
n 1 1.1
""")

psi4.set_options({
  'basis':           'cc-pvdz',
  'scf_type':        'df',
  'restricted_docc': [ 2, 0, 0, 0, 0, 2, 0, 0 ],
  'active':          [ 1, 0, 1, 1, 0, 1, 1, 1 ],
})
psi4.set_module_options('hilbert', {
  'positivity':      'dqg',
})

refscf   = -108.95348837831371
refv2rdm = -109.094404909477

# be sure to save three-index integrals after scf
psi4.core.set_local_option('SCF', 'DF_INTS_IO', 'SAVE')

# get scf wfn
scf_energy,ref_wfn = psi4.energy('scf',return_wfn=True)

# get scf wfn
fci_energy = psi4.energy('fci',return_wfn=False)

# grab options object
options = psi4.core.get_options()
options.set_current_module('HILBERT')

# evaluate v2RDM-DOCI energy
v2rdm = hilbert.v2RDMHelper(ref_wfn,options)
current_energy = v2rdm.compute_energy()


print(scf_energy,fci_energy,current_energy)
