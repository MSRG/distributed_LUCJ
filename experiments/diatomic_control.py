"""Valid diatomic benchmark with an exact reference and a random-bitstring control.

    python diatomic_control.py [n_workers]        # writes manuscript_data/diatomics.csv

For every diatomic (35 molecules x 4 basis sets x L = 1, 3) it collects
  * E_LUCJ  : LUCJ on ibm_quebec  (10^4 shots; no shot scaling, so valid),
  * E_dLUCJ : dLUCJ on ibm_aachen (10^4 nominal shots, correctly shot-scaled; the ibm_quebec dLUCJ runs are not used),
both post-processed with the PySCF solver (10000 samples per batch, 10 iterations, 15 batches),
  * E_FCI   : the exact target-spin ground state of the FCIDUMP written by the hardware run (the circuits are built on
              the fly; the FCIDUMP records their active-space Hamiltonian for reproducibility; the active spaces
              have at most 4,900 determinants), which removes the orbital mismatch that put open-shell SQD energies "below CASCI",
  * E_random: a control in which the hardware bitstrings are replaced by uniformly random bitstrings (same number of unique
              strings) and pushed through the identical SQD call.
"""
import glob
import os
import re
import sys
import warnings
import zlib
from functools import partial

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
BASE = os.path.dirname(os.path.abspath(__file__))
os.chdir(BASE)
# E_dLUCJ comes from the 2026-12-01 reruns on the signed counts (QPD sign + alpha/beta order,
# *_v3_energy_..._pyscf.txt from diatomic_solvers_rerun.py) and the strings are counted in *_signed_counts.npz
# (default since 2026-12-08, as in diatomic_solvers.py); DIATOMIC_V3=0 restores the legacy unsigned inputs.
V3 = os.environ.get("DIATOMIC_V3", "1") == "1"


def read_energy(path):
    lines = open(path).read().split('\n')
    return int(float(lines[4])), float(re.findall(r'-?\d+\.\d+(?:e[-+]?\d+)?', lines[5])[0])


def exact_fci(fcidump):
    """Lowest state of the FCIDUMP Hamiltonian with the target total spin.

    Solves for the lowest Ms = S roots and keeps the lowest one with <S^2> = S(S+1). The spin-penalty method
    (fix_spin_) used before converged to an excited state in 15 open-shell combinations (1.2-73 mEh too high);
    this matches SU(2) DMRG on the same FCIDUMP (classical_data/diatomics/dmrg_fcidump_rerun.py) to 1e-6 Eh.
    """
    from pyscf import fci
    from pyscf.tools import fcidump as fd
    d = fd.read(fcidump)
    norb, nelec, ms2 = d['NORB'], d['NELEC'], d['MS2']
    na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
    s = ms2 / 2
    ndet = fci.cistring.num_strings(norb, na) * fci.cistring.num_strings(norb, nb)
    solver = fci.direct_spin1.FCI()
    solver.max_cycle, solver.conv_tol = 500, 1e-12
    es, cs = solver.kernel(d['H1'], d['H2'], norb, (na, nb), ecore=d['ECORE'], nroots=min(40, ndet))
    es, cs = np.atleast_1d(es), cs if isinstance(cs, list) else [cs]
    match = [e for e, c in zip(es, cs) if abs(fci.spin_op.spin_square(c, norb, (na, nb))[0] - s * (s + 1)) < 1e-4]
    if not match:
        raise RuntimeError(f'no S={s} state among the lowest {len(es)} roots of {fcidump}')
    return float(min(match)), d


def solver_ceiling(fcidump_dict):
    """Same SQD PySCF solver as the hardware runs, but with the complete alpha/beta string space (the best any sampler can do)."""
    from pyscf import fci
    from qiskit_addon_sqd.fermion import solve_sci
    import pyscf.ao2mo
    d = fcidump_dict
    norb, nelec, ms2 = d['NORB'], d['NELEC'], d['MS2']
    na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
    astr = fci.cistring.gen_strings4orblist(range(norb), na)
    bstr = fci.cistring.gen_strings4orblist(range(norb), nb)
    s = ms2 / 2
    r = solve_sci((astr, bstr), d['H1'], pyscf.ao2mo.restore(1, d['H2'], norb), norb, (na, nb), spin_sq=s * (s + 1))
    return float(r.energy + d['ECORE'])


def sqd_random(fcidump_dict, n_strings, seed):
    from qiskit.primitives import BitArray
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    import pyscf.ao2mo
    d = fcidump_dict
    norb, nelec, ms2 = d['NORB'], d['NELEC'], d['MS2']
    na, nb = (nelec + ms2) // 2, (nelec - ms2) // 2
    rng = np.random.default_rng(seed)
    mat = None
    for scale in (1, 10, 100, 1000):            # grow the sample until it contains a valid string (tiny hardware files)
        cand = np.unique(rng.integers(0, 2, size=(n_strings * scale, 2 * norb), dtype=bool), axis=0)
        w = cand.reshape(len(cand), 2, norb).sum(2)                # per-half Hamming weights (halves are equivalent for uniform strings)
        if len(cand) and (np.sum((w[:, 0] == na) & (w[:, 1] == nb)) + np.sum((w[:, 0] == nb) & (w[:, 1] == na))) > 0:
            mat = cand
            break
    assert mat is not None, 'no valid random bitstring found'
    eri = pyscf.ao2mo.restore(1, d['H2'], norb)
    s = ms2 / 2
    res = diagonalize_fermionic_hamiltonian(
        d['H1'], eri, BitArray.from_bool_array(mat), samples_per_batch=10000, norb=norb, nelec=(na, nb),
        num_batches=15, energy_tol=1e-8, occupancies_tol=1e-5, max_iterations=10,
        sci_solver=partial(solve_sci_batch, spin_sq=s * (s + 1)), symmetrize_spin=(ms2 == 0),
        carryover_threshold=1e-4, seed=12345)
    return float(res.energy + d['ECORE']), int(np.prod(res.sci_state.amplitudes.shape)), len(mat)


def one(combo):
    mol, basis, L = combo
    pre = f'{mol}/{basis}/{L}/10000_{mol}_{basis}_{L}_real_ibm_'
    out = dict(molecule=mol, basis=basis, layers=int(L[1:]))
    try:
        fcid = pre + 'aachen_dLUCJ_FCIDUMP'
        out['E_FCI'], d = exact_fci(fcid)
        out['E_ceiling'] = solver_ceiling(d)
        out['norb'], out['nelec'], out['ms2'] = d['NORB'], d['NELEC'], d['MS2']
        out['fci_dim'] = int(np.prod([__import__('math').comb(d['NORB'], (d['NELEC'] + d['MS2']) // 2),
                                      __import__('math').comb(d['NORB'], (d['NELEC'] - d['MS2']) // 2)]))
        tag = '_v3' if V3 else ''
        out['sub_dLUCJ'], out['E_dLUCJ'] = read_energy(pre + f'aachen_dLUCJ{tag}_energy_10000spb_10maxiter_15batches_pyscf.txt')
        out['sub_LUCJ'], out['E_LUCJ'] = read_energy(pre + 'quebec_LUCJ_energy_10000spb_10maxiter_15batches_pyscf.txt')
        z = np.load(f'{mol}/{basis}/{L}/{mol}_{basis}_{L}_real_ibm_quebec_LUCJ_counts.npz', allow_pickle=True)
        out['unique_LUCJ'] = int(len(z['bitstring_matrix_full']))
        z = np.load(pre + ('aachen_dLUCJ_signed_counts.npz' if V3 else 'aachen_dLUCJ_counts.npz'), allow_pickle=True)
        out['unique_dLUCJ'] = int(len(z['bitstring_matrix_full']))
        seed = zlib.crc32(f'{mol}/{basis}/{L}'.encode())          # deterministic (str hash() is randomized per process)
        out['E_random'], out['sub_random'], out['unique_random'] = sqd_random(d, out['unique_LUCJ'], seed)
    except Exception as e:                      # keep going; record the failure
        out['error'] = repr(e)[:160]
    return out


if __name__ == '__main__':
    from multiprocessing import Pool
    combos = sorted({tuple(f.split('/')[:3]) for f in glob.glob('*/*/L*/10000_*_real_ibm_aachen_dLUCJ_counts.npz')})
    if len(sys.argv) > 2:                       # quick test: python diatomic_control.py N n_combos
        combos = combos[:int(sys.argv[2])]
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    with Pool(workers) as p:
        rows = p.map(one, combos, chunksize=2)
    df = pd.DataFrame(rows)
    os.makedirs('manuscript_data', exist_ok=True)
    df.to_csv('manuscript_data/diatomics.csv', index=False)
    print(len(df), 'combos;', int(df.get('error', pd.Series(dtype=object)).notna().sum()), 'errors')
    ok = df[df.E_random.notna()]
    print(f"solver ceiling vs exact FCI: {100 * np.mean(np.abs(ok.E_ceiling - ok.E_FCI) < 1e-6):.0f}% of combos equal within 1e-6 Eh")
    for m in ('LUCJ', 'dLUCJ', 'random'):
        dev = np.abs(ok['E_' + m] - ok.E_ceiling)
        print(f'{m:7s} equals the solver ceiling (<1e-6 Eh): {100 * np.mean(dev < 1e-6):.0f}%; within 1.6 mEh: {100 * np.mean(dev < 1.6e-3):.0f}%; median |E - ceiling| = {np.median(dev) * 1e3:.3g} mEh')
