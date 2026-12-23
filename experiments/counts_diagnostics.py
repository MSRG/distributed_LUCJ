"""Diagnostics on raw hardware counts files, used by HCIAnalysis.ipynb, resource_scaling_tables.py (SI tab:diag) and
manuscript_numbers.py.

dLUCJ rows read the signed recombination (*_dLUCJ_signed_counts.npz, the SQD input since 2026-12-01: per-shot QPD sign
restored, alpha/beta order fixed); the legacy *_dLUCJ_counts.npz holds the same strings with the halves swapped and
weights without the QPD sign, so only the weighted columns (valid_shots_pct, min_excitation_pos) differ between the two.
min_excitation_nz is the closest valid string with nonzero weight, i.e. one that enters configuration recovery when the
quasi-probabilities are mapped to their absolute values (the weighting of every reported dLUCJ energy).

The main analysis only uses valid inputs: dLUCJ -> ibm_pittsburgh, LUCJ -> ibm_quebec
(the ibm_quebec dLUCJ runs used incorrectly scaled shots). ibm_aachen dLUCJ counts (a second backend, used to split
larger-shot runs) are collected too and are compared with the pittsburgh runs in section 4 of HCIAnalysis.ipynb.
"""
import glob
import json
import math
import os
import re
from math import comb

import numpy as np
import pandas as pd

BACKEND = {'dLUCJ': 'ibm_pittsburgh', 'LUCJ': 'ibm_quebec'}          # backend of the main analysis, per method
BACKENDS = [('dLUCJ', 'ibm_pittsburgh'), ('dLUCJ', 'ibm_aachen'), ('LUCJ', 'ibm_quebec'), ('LUCJ', 'ibm_pittsburgh')]   # everything that is collected
SYSTEMS = ([(f'H{c}', b) for c in (18, 26, 34, 42, 50) for b in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ')]
           + [(a, 'STO-3G') for a in ('undecacene', 'dodecacene', 'icosacene', 'henicosacene')])


def counts_path(name, basis, method, shots=80000, backend=None):
    return f'{name}/{basis}/L1/{shots}_{name}_{basis}_L1_real_{backend or BACKEND[method]}_{method}_counts.npz'


def _norb_nelec(d):
    for f in glob.glob(f'{d}/*FCIDUMP'):
        m = re.search(r'NORB=\s*(\d+),\s*NELEC=\s*(\d+)', open(f).read(400))
        if m:
            return int(m.group(1)), int(m.group(2)), 'FCIDUMP'
    return None, None, None


def analyze(f):
    """Statistics of one counts file. Rows of the matrix are unique bitstrings; probs are weights
    (quasi-probabilities, i.e. can be negative, for dLUCJ)."""
    d = os.path.dirname(f)
    z = np.load(f, allow_pickle=True)
    M, p = z['bitstring_matrix_full'], z['probs_arr_full'].astype(float)
    p = p / p.sum()
    n = M.shape[1] // 2
    n0, ne, src = _norb_nelec(d)
    k = ne // 2 if ne else n // 2           # every system here is closed shell with k = n/2
    assert n0 in (None, n)
    H = [M[:, :n], M[:, n:]]
    valid = (H[0].sum(1) == k) & (H[1].sum(1) == k)
    out = dict(n_orb=n, k=k, k_source=src or 'assumed n/2', unique_rows=len(M),
               valid_shots_pct=100 * p[valid].sum(), valid_random_pct=100 * (comb(n, k) / 2 ** n) ** 2,
               negative_weight_rows_pct=100 * (p < 0).mean())
    # which end of the bit string holds the HF occupation: take the one closer to HF
    best = None
    for lo in (True, False):
        ex = [k - (h[:, :k] if lo else h[:, n - k:]).sum(1) for h in H]
        m = np.mean([np.abs(e[valid]).mean() for e in ex]) if valid.any() else np.inf
        if best is None or m < best[0]:
            best = (m, lo, ex)
    _, lo, ex = best
    e_all = np.concatenate([ex[0][valid], ex[1][valid]])
    out['mean_excitation'] = float(e_all.mean()) if len(e_all) else np.nan
    out['mean_excitation_se'] = float(e_all.std(ddof=1) / np.sqrt(len(e_all))) if len(e_all) > 1 else np.nan
    # closest sampled determinant to HF: total excitation level (alpha + beta) of the valid strings. 'nz' (nonzero weight)
    # is what SI Table S8 reports: the v3 dLUCJ energies use abs weighting, so every nonzero-weight string enters
    # configuration recovery. 'pos' restricts to
    # strings with positive weight, i.e. those that keep a nonzero weight after the dLUCJ quasi-probabilities are clipped
    # at zero before configuration recovery and batch sampling (generallucj.PostprocessFulqrum).
    tot = ex[0] + ex[1]
    out['min_excitation'] = int(tot[valid].min()) if valid.any() else -1
    pos = valid & (p > 0)
    out['min_excitation_pos'] = int(tot[pos].min()) if pos.any() else -1
    nz = valid & (p != 0)
    out['min_excitation_nz'] = int(tot[nz].min()) if nz.any() else -1
    out['n_within4'] = int((tot[valid] <= 4).sum())
    out['mean_excitation_random'] = k * (n - k) / n
    # unique valid half-strings (alpha and beta pooled) and how many single / double excitations of the HF determinant they contain
    S = np.unique(np.concatenate([np.packbits(h[valid], axis=1) for h in H]), axis=0)
    U = np.unpackbits(S, axis=1)[:, :n].astype(bool)
    exu = k - (U[:, :k] if lo else U[:, n - k:]).sum(1)
    out['unique_valid_strings'] = len(U)
    out['n_singles'] = k * (n - k)
    out['n_doubles'] = comb(k, 2) * comb(n - k, 2)
    out['singles_found'] = int((exu == 1).sum())
    out['doubles_found'] = int((exu == 2).sum())
    out['singles_cov_pct'] = 100 * out['singles_found'] / out['n_singles']
    out['doubles_cov_pct'] = 100 * out['doubles_found'] / out['n_doubles'] if out['n_doubles'] else np.nan   # H2 has no doubles
    return out


def diag_counts_path(name, basis, method, shots=80000, backend=None):
    """File the diagnostics read: the signed counts for dLUCJ (see the module docstring), the counts file for LUCJ."""
    f = counts_path(name, basis, method, shots, backend)
    return f.replace('_counts.npz', '_signed_counts.npz') if method == 'dLUCJ' else f


def find_counts():
    """Sorted (shots, backend) pairs that have a counts file for any system, e.g. [(80000, 'ibm_pittsburgh'), (2250000, 'ibm_aachen')]."""
    found = set()
    for name, basis in SYSTEMS:
        for f in glob.glob(f'{name}/{basis}/L1/*_{name}_{basis}_L1_real_*_counts.npz'):
            m = re.match(r'(\d+)_.*_real_(ibm_[a-z]+)_(?:d?LUCJ)_counts', os.path.basename(f))
            if m:
                found.add((int(m.group(1)), m.group(2)))
    return sorted(found)


def collect(shots=80000, verbose=True, backends=None):
    """Diagnostics of every counts file with this shot count; `backends` limits it to those backends."""
    rows = []
    for name, basis in SYSTEMS:
        for method, be in BACKENDS:
            if backends is not None and be not in backends:
                continue
            f = diag_counts_path(name, basis, method, shots, be)
            if not os.path.exists(f):
                if os.path.exists(counts_path(name, basis, method, shots, be)):     # dLUCJ run without signed counts
                    rows.append(dict(system=f'{name} {basis}', name=name, basis=basis, method=method, backend=be, shots=shots,
                                     error='no signed counts'))
                continue
            try:
                o = analyze(f)
            except Exception as e:                       # keep going, record the failure
                o = dict(error=repr(e)[:120])
            o.update(system=f'{name} {basis}', name=name, basis=basis, method=method, backend=be, shots=shots,
                     counts_file=os.path.basename(f))
            rows.append(o)
            if verbose:
                print('done', o['system'], method)
    return pd.DataFrame(rows)


def gate_table(shots=80000):
    """Two-qubit gate counts and sampling overhead per half-circuit, from the job metadata (dLUCJ, pittsburgh)."""
    rows = []
    for name, basis in SYSTEMS:
        f = f'{name}/{basis}/L1/{shots}_{name}_{basis}_L1_real_ibm_pittsburgh_dLUCJ_meta.json'
        if not os.path.exists(f):
            continue
        d = json.load(open(f))
        rows.append(dict(system=f'{name} {basis}', name=name, basis=basis, n_qubits=d['n_qubits'],
                         cx_per_half=d['two_qubit_count_alpha'], cx_depth=d['two_qubit_depth'],
                         overhead=d['overhead']))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    # 8x10^4-shot baseline and the 10^6-shot campaign (LUCJ ibm_pittsburgh, dLUCJ ibm_pittsburgh or ibm_aachen)
    pd.concat([collect(80000), collect(1000000)]).to_csv('counts_diagnostics.csv', index=False)
    print('wrote counts_diagnostics.csv')
