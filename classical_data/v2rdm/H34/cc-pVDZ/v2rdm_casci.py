"""Fixed-orbital DQG v2RDM lower bound for H34 on the same (34e,34o) active space as SQD/HCI.

Active space = lowest 34 canonical RHF orbitals (dlucj.classical.run_dice_addon: CASCI on range(0, 34)).
s_tolerance 1e-9 keeps all basis functions, as PySCF does (psi4's default 1e-7 drops two and shifts E_HF by 2.7e-5 Eh).
OPTIMIZE_ORBITALS false: an orbital-optimized v2RDM-CASSCF energy is not a lower bound on the fixed-orbital Hamiltonian.

usage: python v2rdm_casci.py BASIS [THREADS]
"""
import sys
sys.path.insert(0, '/home/grierjones')
import psi4
import hilbert  # noqa: F401  registers the v2rdm-casscf method

basis = sys.argv[1]
threads = int(sys.argv[2]) if len(sys.argv) > 2 else 12
n_act = 34
xyz = '/home/grierjones/distributed_LUCJ/experiments/molecules/hydrogen_chains/H34.xyz'

psi4.set_memory('48 GB')
psi4.set_num_threads(threads)
psi4.core.set_output_file('output.dat', False)
psi4.geometry("0 1\n" + "".join(open(xyz).read().splitlines(True)[2:]) + "units angstrom\nsymmetry d2h\n")
psi4.set_options({'basis': basis, 'scf_type': 'pk', 's_tolerance': 1e-9,
                  'd_convergence': 1e-10, 'e_convergence': 1e-10, 'maxiter': 500})
e_hf, wfn = psi4.energy('hf', return_wfn=True)

# Active orbitals per irrep = the n_act lowest canonical RHF orbitals
eps = sorted((wfn.epsilon_a().get(h, i), h) for h in range(wfn.nirrep()) for i in range(wfn.nmopi()[h]))
active = [0] * wfn.nirrep()
for _, h in eps[:n_act]:
    active[h] += 1
uocc = [wfn.nmopi()[h] - active[h] for h in range(wfn.nirrep())]
print(f'E_HF {e_hf:.10f}  active {active}  gap(34/35) {eps[n_act][0] - eps[n_act - 1][0]:.6f}', flush=True)

psi4.set_options({'restricted_docc': [0] * wfn.nirrep(), 'active': active, 'restricted_uocc': uocc})
psi4.set_module_options('hilbert', {'positivity': 'dqg', 'optimize_orbitals': False,
                                    'r_convergence': 1e-5, 'e_convergence': 1e-6, 'maxiter': 1000000,
                                    'write_checkpoint_file': True, 'checkpoint_frequency': 500})
e_v2rdm = psi4.energy('v2rdm-casscf', ref_wfn=wfn)
print(f'E_v2RDM(DQG) {e_v2rdm:.10f}', flush=True)
