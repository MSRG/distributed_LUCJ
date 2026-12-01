"""SQD test of how the negative dLUCJ quasi-probabilities are turned into sampling weights.

The signed dLUCJ recombination (per-shot QPD sign restored, <run>_signed_counts.npz) gives weights that
can be negative. dlucj.generallucj.quasi_to_probabilities offers three ways to make them a probability
vector for SQD sampling:
  clip     negative weights -> 0, renormalise                      (production behaviour so far)
  nearest  closest probability vector in the 2-norm (Smolin, Gambetta & Smith 2012)
  abs      |w| renormalised
plus, as a reference,
  uniform  every measured string weighted equally (what the PySCF/Dice path does, which ignores weights)

Strings whose weight becomes zero are removed before SQD, so a mode that zeroes a string discards it.

Test set: 3 diatomics per spin state (the largest determinant spaces in each), every basis set and
ansatz depth L1/L3, ibm_aachen 10^4-shot dLUCJ hardware samples. These active spaces (8 orbitals, at
most 4,900 determinants) are fully recovered at the production samples_per_batch, where every mode
gives the FCI energy, so the test uses small samples_per_batch values that leave the SQD subspace
smaller than the full space and make the choice of strings matter.

SQD: the qiskit-addon-sqd configuration-recovery loop (diagonalize_fermionic_hamiltonian) with the PySCF
SCI solver and spin_sq = S(S+1), fed the given weights directly instead of counts from a BitArray.
(Fulqrum is not used because dlucj.fulqum_sqd is closed-shell only.)

Usage:
  python experiments/negative_weight_modes.py [--data <checkout with experiments/>] [--spb 20 50]
         [--seeds 0 1 2] [--batches 5] [--iters 5] [--jobs 8] [--out <csv>]
"""
import argparse
import os
import sys
import warnings
from functools import partial

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

SYSTEMS = {0: ['BF', 'CO', 'FLi'], 1: ['BC', 'BO', 'CN'], 2: ['BN', 'BeO', 'CC']}
BASES = ['STO-3G', 'cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']
LAYERS = [1, 3]
MODES = ['uniform', 'clip', 'nearest', 'abs']


def load_case(data, mol, basis, layers):
    from pyscf import ao2mo
    from pyscf.tools import fcidump
    stem = os.path.join(data, 'experiments', mol, basis, f'L{layers}',
                        f'10000_{mol}_{basis}_L{layers}_real_ibm_aachen_dLUCJ')
    fd = fcidump.read(stem + '_FCIDUMP', verbose=False)
    norb, nelec, ms2 = fd['NORB'], fd['NELEC'], fd['MS2']
    h1 = np.asarray(fd['H1'])
    h2 = ao2mo.restore(1, fd['H2'], norb)
    counts = np.load(stem + '_signed_counts.npz')
    return dict(stem=stem, norb=norb, nelec=((nelec + ms2) // 2, (nelec - ms2) // 2), ms2=ms2,
                ecore=fd['ECORE'], h1=h1, h2=h2,
                bm=counts['bitstring_matrix_full'].astype(bool), w=counts['probs_arr_full'].astype(float))


def weights(w, mode):
    from dlucj.generallucj import quasi_to_probabilities
    if mode == 'uniform':
        return np.full(len(w), 1.0 / len(w))
    return quasi_to_probabilities(w, mode)


def run_sqd(case, probs, spb, seed, batches, iters):
    import qiskit_addon_sqd.fermion as fermion
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    keep = probs > 0
    bm, p = case['bm'][keep], probs[keep] / probs[keep].sum()
    s = case['ms2'] / 2
    solver = partial(solve_sci_batch, spin_sq=s * (s + 1))
    original = fermion.bit_array_to_arrays
    fermion.bit_array_to_arrays = lambda _: (bm, p)      # feed the weights in place of BitArray counts
    try:
        res = diagonalize_fermionic_hamiltonian(
            case['h1'], case['h2'], None, samples_per_batch=spb, norb=case['norb'], nelec=case['nelec'],
            num_batches=batches, max_iterations=iters, sci_solver=solver,
            symmetrize_spin=(case['ms2'] == 0), seed=seed)
    finally:
        fermion.bit_array_to_arrays = original
    dim = int(np.prod(res.sci_state.amplitudes.shape))
    return res.energy + case['ecore'], dim, int(keep.sum())


def one(data, ref, mol, basis, layers, spb, seeds, batches, iters):
    warnings.filterwarnings('ignore')
    case = load_case(data, mol, basis, layers)
    row0 = ref[(ref.molecule == mol) & (ref.basis == basis) & (ref.layers == layers)].iloc[0]
    out = []
    for mode in MODES:
        p = weights(case['w'], mode)
        for seed in seeds:
            e, dim, n_kept = run_sqd(case, p, spb, seed, batches, iters)
            out.append(dict(molecule=mol, basis=basis, layers=layers, ms2=case['ms2'], spb=spb, seed=seed,
                            mode=mode, E=e, E_FCI=row0.E_FCI, err_mEh=(e - row0.E_FCI) * 1e3,
                            E_ceiling=row0.E_ceiling,
                            dim=dim, fci_dim=int(row0.fci_dim),
                            strings_measured=len(case['w']), strings_kept=n_kept,
                            neg_frac_signed=float(np.mean(case['w'] < 0))))
    return out


TABLE = os.path.join(REPO, 'experiments', 'manuscript_tables', 'tab_negative_weight_modes.tex')


def write_table(df, path=TABLE):
    """Rows: spin state x samples per batch, pooled over molecules, basis sets, depths and seeds.
    Columns: median E - E_FCI (mEh) for each mode, then the median paired difference E(mode) - E(clip)
    (same case, samples per batch and seed) for uniform, nearest and abs. The paired difference isolates
    the weighting from the open-shell cases where the spin-targeted solver converges to a higher state
    whatever the sampler (SI Table diatomic_control)."""
    key = ['molecule', 'basis', 'layers', 'spb', 'seed']
    clip = df[df['mode'] == 'clip'].set_index(key).E
    spin = {0: 'singlet', 1: 'doublet', 2: 'triplet'}
    lines = []
    for ms2 in (0, 1, 2):
        for k, spb in enumerate(sorted(df.spb.unique())):
            sub = df[(df.ms2 == ms2) & (df.spb == spb)]
            cells = [spin[ms2] if k == 0 else '', str(spb)]
            for mode in MODES:
                cells.append(f"{abs(sub[sub['mode'] == mode].err_mEh.median()) if abs(sub[sub['mode'] == mode].err_mEh.median()) < 0.005 else sub[sub['mode'] == mode].err_mEh.median():.2f}")
            for mode in ('uniform', 'nearest', 'abs'):
                m = sub[sub['mode'] == mode].set_index(key).E
                d = ((m - clip.loc[m.index]) * 1e3).median()
                cells.append('0.00' if abs(d) < 0.005 else f'${d:+.2f}$')
            lines.append(' & '.join(cells) + r' \\')
        if ms2 < 2:
            lines.append(r'\midrule')
    with open(path, 'w') as f:
        f.write('% generated by experiments/negative_weight_modes.py from manuscript_data/negative_weight_modes.csv\n')
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--table-only', action='store_true', help='rebuild the SI table rows from the existing csv')
    ap.add_argument('--data', default=REPO)
    ap.add_argument('--spb', type=int, nargs='+', default=[20, 50])
    ap.add_argument('--seeds', type=int, nargs='+', default=[0, 1, 2])
    ap.add_argument('--batches', type=int, default=5)
    ap.add_argument('--iters', type=int, default=5)
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--only', default=None, help='molecule filter for a quick check')
    ap.add_argument('--out', default=os.path.join(REPO, 'experiments', 'manuscript_data', 'negative_weight_modes.csv'))
    args = ap.parse_args()
    if args.table_only:
        write_table(pd.read_csv(args.out))
        sys.exit()
    from joblib import Parallel, delayed
    ref = pd.read_csv(os.path.join(args.data, 'experiments', 'manuscript_data', 'diatomics.csv'))
    tasks = [(m, b, l, spb) for ms2, mols in SYSTEMS.items() for m in mols for b in BASES for l in LAYERS
             for spb in args.spb if args.only in (None, m)]
    res = Parallel(n_jobs=args.jobs, verbose=5)(
        delayed(one)(args.data, ref, m, b, l, spb, args.seeds, args.batches, args.iters) for m, b, l, spb in tasks)
    df = pd.DataFrame([r for rs in res for r in rs])
    df.to_csv(args.out, index=False)
    write_table(df)
    print(df.groupby(['ms2', 'spb', 'mode']).err_mEh.agg(['median', 'mean', 'max']).round(2).to_string())
