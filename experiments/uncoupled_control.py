"""Uncoupled control (Arno 11-27 point 6): drop every alpha-beta interaction of the dLUCJ ansatz (the gates that
are cut, so kappa = 1) and sample the resulting product state noiselessly, then run SQD with the hardware settings
(8e4 shots, 20000 samples per batch, 10 iterations, n_b = 10, carryover 1e-4, seed 12345).

For comparison it also samples the coupled ansatz that dLUCJ cuts (alpha-beta pairs on every orbital, 'alltoall')
where the full state vector fits in memory (H2, H10).

Without alpha-beta terms the spin-balanced UCJ operator factorizes into identical alpha and beta parts, so the
alpha factor is obtained by applying the operator to the HF state with nelec = (n_alpha, 0), and alpha and beta
strings are drawn independently from it. This makes H18 (C(18,9) = 48620 amplitudes per sector) cheap.

Usage: python uncoupled_control.py [H2 H10 H18] ; writes manuscript_data/uncoupled_control.csv (appends rows)."""
import os, sys, time, tempfile, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, pyscf, pyscf.cc, pyscf.mcscf, pyscf.ao2mo
import ffsim
from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
from functools import partial
from qiskit.primitives import BitArray

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'manuscript_data', 'uncoupled_control.csv')
SHOTS, SPB, MAXIT, NB, CARRY, SEED = 80_000, 20_000, 10, 10, 1e-4, 12345
COUPLED_MAX_DIM = 2_000_000  # full state-vector dimension up to which the coupled ansatz is also sampled

params = pd.read_excel(os.path.join(HERE, 'h2n_parameters.xlsx'), index_col=0)
refs = pd.read_csv(os.path.join(HERE, 'manuscript_data', 'classical_refs.csv'))
systems = sys.argv[1:] or ['H2', 'H10', 'H18']


def setup(row):
    mol = pyscf.gto.Mole()
    mol.build(atom=os.path.join(HERE, row['structure']), basis=row['basis'], symmetry=row['sym'],
              spin=int(row['spin_sq']), charge=int(row['charge']), verbose=0)
    scf = pyscf.scf.RHF(mol).run()
    act = list(eval(row['active_space']))
    norb, nelec = len(act), mol.nelectron  # all electrons are active in the chains
    cas = pyscf.mcscf.CASCI(scf, norb, nelec)
    mo = cas.sort_mo(act, base=0)
    h1, ecore = cas.get_h1cas(mo)
    h2 = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), norb)
    cc = pyscf.cc.CCSD(scf, frozen=[i for i in range(scf.mo_coeff.shape[1]) if i not in act]).run()
    return scf, norb, (nelec // 2, nelec // 2), h1, h2, ecore, cc


def ucj(norb, cc, ab_pairs):
    aa = [(p, p + 1) for p in range(norb - 1)]
    return ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2=cc.t2, t1=cc.t1, n_reps=1, interaction_pairs=(aa, ab_pairs))


def bits_to_matrix(alpha_ints, beta_ints, norb):
    # qiskit-addon-sqd bitstring matrix: columns are [beta (high qubits) | alpha (low qubits)], qubit 0 rightmost
    a = ((alpha_ints[:, None] >> np.arange(norb)) & 1)[:, ::-1]
    b = ((beta_ints[:, None] >> np.arange(norb)) & 1)[:, ::-1]
    return np.hstack([b, a]).astype(bool)


def sample_uncoupled(norb, nel, cc, rng):
    op = ucj(norb, cc, [])
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, (nel[0], 0)), op, norb=norb, nelec=(nel[0], 0))
    p = np.abs(vec) ** 2
    p /= p.sum()
    strings = ffsim.addresses_to_strings(np.arange(len(p)), norb, (nel[0], 0), bitstring_type=ffsim.BitstringType.INT)
    ia = rng.choice(len(p), size=SHOTS, p=p)
    ib = rng.choice(len(p), size=SHOTS, p=p)
    return bits_to_matrix(np.asarray(strings)[ia], np.asarray(strings)[ib], norb)


def sample_coupled(norb, nel, cc, rng):
    op = ucj(norb, cc, [(p, p) for p in range(norb)])
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nel), op, norb=norb, nelec=nel)
    s = ffsim.sample_state_vector(vec, norb=norb, nelec=nel, shots=SHOTS, bitstring_type=ffsim.BitstringType.INT,
                                  concatenate=False, seed=rng)
    alpha, beta = s
    return bits_to_matrix(np.asarray(alpha), np.asarray(beta), norb)


def sqd(h1, h2, ecore, bits, norb, nel):
    t = time.time()
    res = diagonalize_fermionic_hamiltonian(h1, h2, BitArray.from_bool_array(bits, order='big'), samples_per_batch=SPB, norb=norb, nelec=nel,
                                            num_batches=NB, max_iterations=MAXIT, sci_solver=partial(solve_sci_batch, spin_sq=0),
                                            symmetrize_spin=True, carryover_threshold=CARRY, seed=SEED)
    return res.energy + ecore, int(np.prod(res.sci_state.amplitudes.shape)), time.time() - t


rows = []
for name in systems:
    for basis in ['STO-3G', 'cc-pVDZ', 'cc-pVTZ']:
        row = params[(params['structure'].str.endswith(f'/{name}.xyz')) & (params['basis'] == basis)].iloc[0]
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            scf, norb, nel, h1, h2, ecore, cc = setup(row)
            os.chdir(HERE)
        ref = refs[(refs['name'] == name) & (refs['basis'] == basis)]
        e_ref = float(ref['E_best'].iloc[0]) if len(ref) else np.nan
        e_hf = scf.e_tot
        dim = ffsim.dim(norb, nel)
        for kind, sampler in [('uncoupled', sample_uncoupled), ('coupled', sample_coupled)]:
            if kind == 'coupled' and dim > COUPLED_MAX_DIM:
                continue
            bits = sampler(norb, nel, cc, np.random.default_rng(SEED))
            e, d, dt = sqd(h1, h2, ecore, bits, norb, nel)
            r = dict(system=name, basis=basis, ansatz=kind, norb=norb, shots=SHOTS, n_b=NB, E_sqd=e, dim_final=d,
                     E_HF=e_hf, E_ref=e_ref, err_mEh=(e - e_ref) * 1e3,
                     corr_recovered_pct=100 * (e_hf - e) / (e_hf - e_ref) if np.isfinite(e_ref) else np.nan,
                     seconds=round(dt, 1))
            print(r, flush=True)
            rows.append(r)
            df = pd.DataFrame(rows)
            if os.path.exists(OUT):
                old = pd.read_csv(OUT)
                old = old[~old.set_index(['system', 'basis', 'ansatz']).index.isin(df.set_index(['system', 'basis', 'ansatz']).index)]
                df = pd.concat([old, df], ignore_index=True)
            df.to_csv(OUT, index=False)
