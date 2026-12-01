"""Signed QPD recombination of dLUCJ hardware counts (fix for the 11-27 sign omission).

RunDevice() and check_counts.ipynb weighted each joined alpha|beta shot by the subexperiment
coefficient c_i only. qiskit-addon-cutting also multiplies each shot by (-1)^parity of the
`qpd_measurements` bits of both halves. This script rebuilds the counts with that sign.

Inputs (read only):
  ~/dLUCJ_qpd_raw/<general_name>_qpdraw.npz   raw IBM registers (fetched 2026-12-01, fetch.py there)
  experiments/.../<general_name>_meta.json     subexperiment coefficients saved at submission
  experiments/.../<general_name>_counts.npz    existing (unsigned) counts, used only as a check
Outputs (new files, never overwrites anything):
  experiments/.../<general_name>_signed_counts.npz   same keys as counts.npz; probs may be negative
  experiments/manuscript_data/qpd_signed_summary.csv  one row per run

Alpha is the earlier-created job of the batch (label 0, submitted first by RunDevice).
The unsigned rebuild from the raw bits must reproduce the existing counts.npz before the
signed file is written.

Usage: python experiments/qpd_signed_recombine.py [glob filter, e.g. 80000_H34]
"""
import csv
import glob
import json
import os
import sys

import numpy as np
from qiskit.primitives import BitArray

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.expanduser('~/dLUCJ_qpd_raw')
SUMMARY = os.path.join(REPO, 'experiments', 'manuscript_data', 'qpd_signed_summary.csv')


def find_run_dir(general_name):
    hits = glob.glob(os.path.join(REPO, 'experiments', '*', '*', 'L*', general_name + '_meta.json'))
    if len(hits) != 1:
        raise RuntimeError(f'{general_name}: {len(hits)} meta.json matches')
    return os.path.dirname(hits[0])


def bitarray(raw, key):
    return BitArray(raw[key], int(raw[key + '_nbits']))


def parity(ba):
    if ba.num_bits == 0:
        return np.zeros(ba.num_shots, dtype=np.int64)
    return ba.to_bool_array().sum(axis=1) % 2


def accumulate(rows, weights):
    """Sum weights over identical packed rows. rows: (n, nbytes) uint8."""
    rows = np.ascontiguousarray(rows)
    view = rows.view(np.dtype((np.void, rows.shape[1]))).ravel()
    uniq, inv = np.unique(view, return_inverse=True)
    w = np.bincount(inv.ravel(), weights=weights, minlength=len(uniq))
    return uniq.view(np.uint8).reshape(len(uniq), rows.shape[1]), w


def to_bool_matrix(packed, num_bits):
    strs = BitArray(packed, num_bits).get_bitstrings()
    return np.array([[ch == '1' for ch in s] for s in strs], dtype=bool)


def keyset(bool_mat):
    return {r.tobytes(): i for i, r in enumerate(np.packbits(bool_mat, axis=1))}


def process(general_name):
    raw = np.load(os.path.join(RAW, general_name + '_qpdraw.npz'))
    meta_raw = json.loads(str(raw['meta']))
    run_dir = find_run_dir(general_name)
    meta = json.load(open(os.path.join(run_dir, general_name + '_meta.json')))
    coeffs = np.asarray(meta['coefficients'], dtype=float)
    n_pubs = [j['n_pubs'] for j in meta_raw['jobs']]
    if n_pubs != [len(coeffs)] * 2:
        raise RuntimeError(f'{general_name}: pubs {n_pubs} vs {len(coeffs)} coefficients')

    all_rows, w_uns, w_sgn = [], [], []
    n_bits = None
    n_with_qpd = 0
    for i, c in enumerate(coeffs):
        a_obs, b_obs = bitarray(raw, f'0_{i}_observable_measurements'), bitarray(raw, f'1_{i}_observable_measurements')
        qa = bitarray(raw, f'0_{i}_qpd_measurements') if f'0_{i}_qpd_measurements' in raw else None
        qb = bitarray(raw, f'1_{i}_qpd_measurements') if f'1_{i}_qpd_measurements' in raw else None
        pa = parity(qa) if qa is not None else np.zeros(a_obs.num_shots, dtype=np.int64)
        pb = parity(qb) if qb is not None else np.zeros(b_obs.num_shots, dtype=np.int64)
        sign = 1 - 2 * ((pa + pb) % 2)
        n_with_qpd += int((sign < 0).any())
        joined = BitArray.concatenate_bits([a_obs, b_obs])      # same join as RunDevice
        n_bits = joined.num_bits
        rows, w = accumulate(joined.array, np.full(joined.num_shots, c))
        _, ws = accumulate(joined.array, c * sign)
        all_rows.append(rows); w_uns.append(w); w_sgn.append(ws)

    rows = np.concatenate(all_rows)
    uniq, wu = accumulate(rows, np.concatenate(w_uns))
    _, ws = accumulate(rows, np.concatenate(w_sgn))
    bm = to_bool_matrix(uniq, n_bits)

    # --- check: unsigned rebuild must match the existing counts.npz ---
    old = np.load(os.path.join(run_dir, general_name + '_counts.npz'))
    old_bm, old_p = old['bitstring_matrix_full'], old['probs_arr_full']
    pu = wu / wu.sum()
    check = 'mismatch'
    half = n_bits // 2
    for label, mat in (('same_order', bm), ('halves_swapped', np.concatenate([bm[:, half:], bm[:, :half]], axis=1))):
        new_keys = keyset(mat)
        old_keys = keyset(old_bm)
        if new_keys.keys() == old_keys.keys():
            idx = np.array([new_keys[k] for k in old_keys])
            dev = float(np.abs(pu[idx] - old_p).max())
            if dev < 1e-9:
                check = label
                break
    if check == 'mismatch':
        raise RuntimeError(f'{general_name}: unsigned rebuild does not reproduce counts.npz; nothing written')

    out = os.path.join(run_dir, general_name + '_signed_counts.npz')
    ps = ws / ws.sum()
    if os.path.exists(out):      # never overwrite: accept only an identical earlier output
        prev = np.load(out)
        if not (np.array_equal(prev['bitstring_matrix_full'], bm) and np.allclose(prev['probs_arr_full'], ps, atol=1e-15)):
            raise RuntimeError(f'{out} exists and differs; refusing to overwrite')
        written = 'existing_identical'
    else:
        np.savez(out, bitstring_matrix_full=bm, probs_arr_full=ps)
        written = 'new'

    sign_changed = float(np.mean(np.sign(wu) != np.sign(ws)))
    return dict(general_name=general_name, n_subexp=len(coeffs), n_subexp_with_negative_shots=n_with_qpd,
                distinct=len(wu), unsigned_check=check,
                neg_frac_unsigned=float(np.mean(wu < 0)), neg_frac_signed=float(np.mean(ws < 0)),
                sign_changed_frac=sign_changed,
                tv_signed_vs_unsigned=float(0.5 * np.abs(ps - pu).sum()),
                signed_weight_sum_over_unsigned=float(ws.sum() / wu.sum()),
                session_id=meta_raw['session_id'],
                alpha_job=meta_raw['jobs'][0]['job_id'], beta_job=meta_raw['jobs'][1]['job_id'],
                output=os.path.relpath(out, REPO), output_status=written)


if __name__ == '__main__':
    filt = sys.argv[1] if len(sys.argv) > 1 else ''
    names = sorted(os.path.basename(p)[:-len('_qpdraw.npz')] for p in glob.glob(os.path.join(RAW, '*_qpdraw.npz')))
    names = [n for n in names if filt in n]
    rows = []
    if os.path.exists(SUMMARY):
        rows = [r for r in csv.DictReader(open(SUMMARY)) if r['general_name'] not in names]
    for n in names:
        try:
            r = process(n)
            print('ok', n, r['unsigned_check'], f"distinct={r['distinct']} sign_changed={r['sign_changed_frac']:.3f} "
                  f"TV={r['tv_signed_vs_unsigned']:.4f}", flush=True)
            rows.append(r)
        except Exception as e:
            print('FAIL', n, e, flush=True)
    if rows:
        keys = list(rows[-1].keys())
        with open(SUMMARY, 'w', newline='') as f:
            wr = csv.DictWriter(f, fieldnames=keys); wr.writeheader(); wr.writerows(sorted(rows, key=lambda r: r['general_name']))
