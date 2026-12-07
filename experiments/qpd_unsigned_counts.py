"""Unsigned dLUCJ counts in the corrected alpha|beta order: the hardware uncoupled control (Arno 11-27 pt 6, 12-07 pt 2).

Dropping the (-1)^parity(qpd bits) factor from the QPD recombination gives, in the noiseless limit, the circuit with
the cut alpha-beta gates deleted (exact for H2-H8, see dlucj-qpd-sign-omission). This script rebuilds the unsigned
counts from the raw IBM registers with exactly the same join and row set as qpd_signed_recombine.py, so the
UNSIGNED and signed files differ only in the per-string weights.

Inputs (read only): ~/dLUCJ_qpd_raw/<general_name>_qpdraw.npz, <general_name>_meta.json, <general_name>_signed_counts.npz
Output (new file, never overwrites a different one): <general_name>_UNSIGNED_counts.npz

Usage: python experiments/qpd_unsigned_counts.py [glob filter, e.g. 80000_H]
"""
import glob
import json
import os
import sys

import numpy as np

from qpd_signed_recombine import RAW, accumulate, bitarray, find_run_dir, to_bool_matrix
from qiskit.primitives import BitArray


def process(general_name):
    raw = np.load(os.path.join(RAW, general_name + '_qpdraw.npz'))
    run_dir = find_run_dir(general_name)
    coeffs = np.asarray(json.load(open(os.path.join(run_dir, general_name + '_meta.json')))['coefficients'], dtype=float)

    all_rows, w_uns = [], []
    for i, c in enumerate(coeffs):
        a_obs, b_obs = bitarray(raw, f'0_{i}_observable_measurements'), bitarray(raw, f'1_{i}_observable_measurements')
        joined = BitArray.concatenate_bits([a_obs, b_obs])      # same join as qpd_signed_recombine / RunDevice
        n_bits = joined.num_bits
        rows, w = accumulate(joined.array, np.full(joined.num_shots, c))
        all_rows.append(rows); w_uns.append(w)
    uniq, wu = accumulate(np.concatenate(all_rows), np.concatenate(w_uns))
    bm = to_bool_matrix(uniq, n_bits)
    pu = wu / wu.sum()

    signed = np.load(os.path.join(run_dir, general_name + '_signed_counts.npz'))
    if not np.array_equal(signed['bitstring_matrix_full'], bm):
        raise RuntimeError(f'{general_name}: string set/order differs from signed_counts.npz; nothing written')

    out = os.path.join(run_dir, general_name + '_UNSIGNED_counts.npz')
    if os.path.exists(out):
        prev = np.load(out)
        if not (np.array_equal(prev['bitstring_matrix_full'], bm) and np.allclose(prev['probs_arr_full'], pu, atol=1e-15)):
            raise RuntimeError(f'{out} exists and differs; refusing to overwrite')
        status = 'existing_identical'
    else:
        np.savez(out, bitstring_matrix_full=bm, probs_arr_full=pu)
        status = 'new'
    tv = 0.5 * np.abs(pu - signed['probs_arr_full']).sum()
    return status, len(pu), float(np.mean(wu < 0)), tv


if __name__ == '__main__':
    filt = sys.argv[1] if len(sys.argv) > 1 else ''
    names = sorted(os.path.basename(p)[:-len('_qpdraw.npz')] for p in glob.glob(os.path.join(RAW, '*_qpdraw.npz')))
    for n in [n for n in names if filt in n]:
        try:
            st, d, neg, tv = process(n)
            print(f'ok {n} {st} distinct={d} neg_frac={neg:.3f} TV(signed,unsigned)={tv:.4f}', flush=True)
        except Exception as e:
            print('FAIL', n, e, flush=True)
