def test_v2rdm():
    #! cc-pvdz N2 (6,6) active space Test DQG

    print('        N2 / cc-pVDZ / DQG(6,6), scf_type = DF, rNN = 1.1 A')

    import psi4

    import sys
    sys.path.insert(0, '..')
    import hilbert

    n2 = psi4.geometry("""
    0 1
    n
    n 1 r
    """)

    psi4.set_options({
      'basis':           'cc-pvdz',
      'scf_type':        'df',
      'd_convergence':   1e-10,
      'maxiter':         500,
      'restricted_docc': [ 2, 0, 0, 0, 0, 2, 0, 0 ],
      'active':          [ 1, 0, 1, 1, 0, 1, 1, 1 ],
      'r_convergence':   1e-5,
      'e_convergence':   1e-4,
    })
    psi4.set_module_options('hilbert', {
      'positivity':      'dqg',
      'maxiter':         20000,
    })

    psi4.activate(n2)

    n2.r     = 1.1
    refscf   = -108.95348837831371
    refv2rdm = -109.094404909477

    # be sure to save three-index integrals after scf
    psi4.core.set_local_option('SCF', 'DF_INTS_IO', 'SAVE')

    # get scf wfn
    scf_energy,ref_wfn = psi4.energy('scf',return_wfn=True)

    # grab options object
    options = psi4.core.get_options()
    options.set_current_module('HILBERT')

    # evaluate v2RDM-DOCI energy
    v2rdm = hilbert.v2RDMHelper(ref_wfn,options)
    current_energy = v2rdm.compute_energy()

    assert psi4.compare_values(refscf, psi4.variable("SCF TOTAL ENERGY"), 8, "SCF total energy")
    assert psi4.compare_values(refv2rdm, psi4.variable("CURRENT ENERGY"), 5, "v2RDM-CASSCF total energy")

test_v2rdm()
