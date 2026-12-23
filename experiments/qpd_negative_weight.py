"""Negative quasi-probability weights in the recombined dLUCJ counts (writes manuscript_data/qpd_negative_weight.csv).

The recombined counts file of a dLUCJ run (`*_dLUCJ_counts.npz`) has one row per distinct bit string
(`bitstring_matrix_full`) and its quasi-probability weight (`probs_arr_full`). Every QPD subexperiment i runs for the
same number of shots, and its counts are multiplied by its coefficient c_i, some of which are negative. Before
configuration recovery, generallucj.PostprocessFulqrum sets the negative weights to zero and renormalizes the rest.

Columns per run:
  neg_strings_pct         share of the distinct strings whose weight is negative
  neg_abs_weight_pct      share of the total absolute weight sum|w| on the negative strings (the mass the clipping removes)
  neg_abs_weight_qpd_pct  the same share predicted from the QPD coefficients alone, sum_{c_i<0}|c_i| / sum_i|c_i|
                          (from the meta json). It equals neg_abs_weight_pct whenever no string comes out of two
                          subexperiments, so the measured share is set by the decomposition, not by the hardware samples.
  distinct_per_shot       distinct strings / total shots; 1 means every shot gave a new string. Below 1 (H2-H18 and the
                          diatomics) strings recur across subexperiments, opposite-sign counts partly cancel, and the
                          measured share falls below the QPD prediction.
  weight_levels           number of distinct nonzero |w| values (one per |c_i| times the multiplicity of a string)
  kappa                   sum_i |c_i|

manuscript_numbers.py turns the H34 STO-3G rows into \\negstrHthreefourLo/Hi and \\negabsHthreefour, quoted in
Methods (Circuit cutting and sampling overhead).

    python qpd_negative_weight.py                      # counts read from, and CSV written into, this experiments/ dir
    python qpd_negative_weight.py --data ~/distributed_LUCJ/experiments   # counts from another checkout
"""
import argparse
import glob
import json
import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'manuscript_data', 'qpd_negative_weight.csv')
# dLUCJ runs of the analysis: chains/acenes on ibm_pittsburgh (8x10^4, 10^6) and ibm_aachen (10^6), diatomics on
# ibm_aachen (10^4). The ibm_quebec dLUCJ files used incorrectly scaled shots and are skipped.
BACKENDS = ('ibm_pittsburgh', 'ibm_aachen')
# --signed (default since 2026-12-08): the *_dLUCJ_signed_counts.npz files (qpd_signed_recombine.py), whose weights include
# the per-shot QPD parity sign and are the input of the v3 SQD reruns. --unsigned reads the pre-fix *_dLUCJ_counts.npz.
SUFFIX = '_dLUCJ_signed_counts.npz'
PAT = re.compile(r'(\d+)_(.+?)_(STO-3G|cc-pVDZ|cc-pVTZ|cc-pVQZ)_(L\d)_real_(ibm_[a-z]+)_dLUCJ(?:_signed)?_counts\.npz$')


def group(name):
    if re.fullmatch(r'H\d+', name):
        return 'chain'
    return 'acene' if name.endswith('acene') else 'diatomic'


def analyze(f):
    p = np.load(f, allow_pickle=True)['probs_arr_full'].astype(float)
    a = np.abs(p)
    neg = p < 0
    out = dict(distinct_strings=len(p), neg_strings_pct=100 * neg.mean(), neg_abs_weight_pct=100 * a[neg].sum() / a.sum(),
               weight_levels=len(np.unique(np.round(a[a > 0] / a[a > 0].min(), 4))))
    meta = f.replace('_signed_counts.npz', '_counts.npz').replace('_counts.npz', '_meta.json')
    if os.path.exists(meta):
        m = json.load(open(meta))
        c = np.asarray(m['coefficients'], float)
        out.update(n_subexperiments=len(c), kappa=np.abs(c).sum(),
                   neg_abs_weight_qpd_pct=100 * np.abs(c[c < 0]).sum() / np.abs(c).sum())
        if m.get('shots_per_subcircuit'):
            out['distinct_per_shot'] = len(p) / (len(c) * m['shots_per_subcircuit'])
    return out


def collect(data=HERE):
    rows = []
    for f in sorted(glob.glob(os.path.join(data, '*/*/L*/*' + SUFFIX))):   # three levels deep: skips bak_counts_*/
        mt = PAT.search(os.path.basename(f))
        if not mt or mt.group(5) not in BACKENDS:
            continue
        shots, name, basis, L, be = mt.groups()
        o = dict(group=group(name), name=name, basis=basis, L=L, shots=int(shots), backend=be,
                 file=os.path.relpath(f, data))
        try:
            o.update(analyze(f))
        except Exception as e:                                                      # keep going, record the failure
            o['error'] = repr(e)[:120]
        rows.append(o)
    return pd.DataFrame(rows)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--data', default=HERE, help='experiments/ directory holding the counts files (default: this one)')
    ap.add_argument('--out', default=OUT)
    ap.add_argument('--unsigned', action='store_true', help='read the pre-fix unsigned *_dLUCJ_counts.npz instead')
    args = ap.parse_args()
    if args.unsigned:
        SUFFIX = '_dLUCJ_counts.npz'
    df = collect(os.path.expanduser(args.data))
    df.to_csv(args.out, index=False)
    print(f'wrote {args.out} ({len(df)} runs)')
    gap = (df.neg_abs_weight_pct - df.neg_abs_weight_qpd_pct).abs()
    print(f'max |measured - QPD-predicted| negative-weight share: {gap.max():.2e} percentage points')
    cols = ['name', 'basis', 'shots', 'backend', 'distinct_strings', 'neg_strings_pct', 'neg_abs_weight_pct',
            'neg_abs_weight_qpd_pct', 'distinct_per_shot']
    print(df[df.group != 'diatomic'][cols].to_string(index=False, float_format='%.2f'))
