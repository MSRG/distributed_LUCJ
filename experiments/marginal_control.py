"""Marginal-recombination control for the LUCJ hardware samples (Arno, round 4, M9/S11).

dLUCJ samples its alpha and beta halves on two independent circuits, and the joint bitstrings
are formed by per-shot concatenation (combine_subsystem_counts), so its alpha and beta halves
are uncorrelated by construction. This control gives the monolithic LUCJ samples the same
structure: it keeps every shot's alpha half, randomly permutes the beta halves across shots,
and runs the same SQD post-processing as the production v2 run. The per-half marginal
distributions are unchanged exactly. Only the alpha-beta correlation within a shot is destroyed.

If the recovered fraction rises toward the dLUCJ value, the dLUCJ advantage comes from the
independent-product sampling structure and not from fewer noisy operations per subcircuit.

Usage (from experiments/):
    python marginal_control.py --build-only            # write the permuted counts file
    python marginal_control.py --num-batches 10        # build if needed, then run SQD
"""
import argparse
import json
import os

import numpy as np

SYSTEM = dict(
    structure='molecules/hydrogen_chains/H34.xyz', basis='STO-3G', active_space=range(0, 34),
    sym='Dooh', spin_sq=0, charge=0, n_froz=0, layers=1, backend='ibm_pittsburgh', n_shots=1000000,
)
BASE = 'H34/STO-3G/L1/1000000_H34_STO-3G_L1_real_ibm_pittsburgh_LUCJ'


def build_marginal_counts(src, dst, norb, seed):
    d = np.load(src)
    bm, probs = d['bitstring_matrix_full'], d['probs_arr_full']
    shots = np.round(probs * SYSTEM['n_shots']).astype(np.int64)
    if not np.allclose(probs * SYSTEM['n_shots'], shots) or shots.sum() != SYSTEM['n_shots']:
        raise ValueError("counts file is not integer shot counts; cannot permute per shot")
    per_shot = np.repeat(bm, shots, axis=0)  # one row per shot
    # qiskit-addon-sqd convention: columns [:norb] are beta (left), [norb:] are alpha (right)
    rng = np.random.default_rng(seed)
    per_shot[:, :norb] = per_shot[rng.permutation(len(per_shot)), :norb]
    rows, mult = np.unique(per_shot, axis=0, return_counts=True)
    # marginals must be identical to the source
    for sl in (slice(0, norb), slice(norb, 2 * norb)):
        a = np.unique(np.repeat(bm, shots, axis=0)[:, sl], axis=0, return_counts=True)
        b = np.unique(per_shot[:, sl], axis=0, return_counts=True)
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    np.savez(dst, bitstring_matrix_full=rows, probs_arr_full=mult / mult.sum())
    return len(bm), len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--num-batches', type=int, default=10)
    ap.add_argument('--max-iterations', type=int, default=10)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--build-only', action='store_true')
    args = ap.parse_args()

    norb = len(SYSTEM['active_space'])
    src = f'{BASE}_counts.npz'
    dst = f'{BASE}_MARGINAL{args.seed}_counts.npz'
    if not os.path.exists(dst):
        n_src, n_dst = build_marginal_counts(src, dst, norb, args.seed)
        print(f"wrote {dst}: {n_src} -> {n_dst} distinct bitstrings")
    if args.build_only:
        return

    from dlucj.generallucj import LUCJ
    lucj = LUCJ(SYSTEM['structure'], SYSTEM['basis'], SYSTEM['sym'], n_froz=SYSTEM['n_froz'],
                active_space=SYSTEM['active_space'], n_electrons=None, n_orbitals=None,
                spin_sq=SYSTEM['spin_sq'], charge=SYSTEM['charge'], pattern='heavyhex', layers=1,
                device='real', shots=SYSTEM['n_shots'], optimization_level=3,
                channel='ibm_quantum_platform', instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=False, backend_name=SYSTEM['backend'], samples_per_batch=20000,
                max_iterations=args.max_iterations, num_batches=args.num_batches, max_cycle=200,
                save_molden=False, n_jobs=os.environ.get("SLURM_NTASKS"), verbose=True)
    lucj(runjobs=False, postprocess=True, bitarraypath=dst, usefulqrum=True)

    tag = f'20000spb_{args.max_iterations}maxiter_{args.num_batches}batches'
    out = f'{BASE}_MARGINAL{args.seed}_v2_energy_{tag}.json'
    result = dict(
        name='H34', basis=SYSTEM['basis'], backend=SYSTEM['backend'], method='LUCJ',
        control='marginal_recombination', permutation_seed=args.seed, layers=1,
        n_shots=SYSTEM['n_shots'], samples_per_batch=20000, max_iterations=args.max_iterations,
        num_batches=args.num_batches,
        final_energy=float(lucj.total_energy), min_energy=float(lucj.min_energy),
        mean_energy=float(lucj.mean_energy), std_energy=float(lucj.std_energy),
        final_subspace_dimension=int(lucj.subspace_dimension),
        min_subspace_dimension=int(lucj.min_subspace_dimension),
        max_subspace_dimension=int(lucj.max_subspace_dimension),
    )
    with open(out, 'w') as f:
        json.dump(result, f, indent=2)
    print(result)


if __name__ == '__main__':
    main()
