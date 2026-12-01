"""Write the per-run records that RunDevice has produced since 2026-12-01 for the dLUCJ runs made before it.

For each ~/dLUCJ_qpd_raw/<run>_qpdraw.npz (raw IBM registers pulled read-only by fetch.py in that folder),
this writes next to the run's existing <run>_meta.json:

  <run>_raw_registers_alpha.npz   observable + qpd bits of every alpha subexperiment, same layout as RunDevice
  <run>_raw_registers_beta.npz    the same for beta
  <run>_job_metadata.json         alpha/beta job ids by label, batch session, backend, creation times,
                                  shots, coefficients, cuts and overhead (from _meta.json), and file names

Alpha is the earlier-created job of the batch: RunDevice submitted label 0 (alpha, qubits 0..n-1) first.
(service.jobs(session_id=...) lists newest first, which is how the 10-28 re-extraction swapped the halves.)

Fields the old runs did not record are null: coefficient types, package versions, repo commit, twirling.
num_samples is 1000 for every run (the only value generallucj.py has ever used).

Nothing existing is overwritten: an existing output is accepted only if identical, otherwise the run fails.

Usage: python experiments/export_dlucj_run_records.py [filter substring] [--data <dir holding experiments/>]
"""
import argparse
import glob
import json
import os

import numpy as np

RAW = os.path.expanduser('~/dLUCJ_qpd_raw')
REGS = ('observable_measurements', 'qpd_measurements')
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def find_meta(name):
    hits = glob.glob(os.path.join(REPO, 'experiments', '*', '*', 'L*', name + '_meta.json'))
    if len(hits) != 1:
        raise RuntimeError(f'{len(hits)} _meta.json matches')
    return hits[0]


def half_arrays(raw, label, n_pubs):
    out = {}
    for i in range(n_pubs):
        for reg in REGS:
            k = f'{label}_{i}_{reg}'
            if k in raw.files:
                out[f'subexp{i:04d}_{reg}'] = raw[k]
                out[f'subexp{i:04d}_{reg}_num_bits'] = np.int64(raw[k + '_nbits'])
            else:
                out[f'subexp{i:04d}_{reg}'] = np.zeros((0, 0), dtype=np.uint8)
                out[f'subexp{i:04d}_{reg}_num_bits'] = np.int64(0)
    return out


def write_npz(path, arrays):
    if os.path.exists(path):
        old = np.load(path)
        same = set(old.files) == set(arrays) and all(np.array_equal(old[k], arrays[k]) for k in arrays)
        if not same:
            raise RuntimeError(f'{os.path.basename(path)} exists and differs')
        return 'existing_identical'
    np.savez_compressed(path, **arrays)
    return 'new'


def write_json(path, obj):
    text = json.dumps(obj, indent=2, default=str)
    if os.path.exists(path):
        if open(path).read() != text:
            raise RuntimeError(f'{os.path.basename(path)} exists and differs')
        return 'existing_identical'
    with open(path, 'w') as f:
        f.write(text)
    return 'new'


def process(name):
    raw = np.load(os.path.join(RAW, name + '_qpdraw.npz'))
    fetched = json.loads(str(raw['meta']))
    meta_path = find_meta(name)
    run_dir = os.path.dirname(meta_path)
    meta = json.load(open(meta_path))
    coeffs = [float(c) for c in meta['coefficients']]
    jobs = fetched['jobs']
    if [j['label'] for j in jobs] != [0, 1] or [j['n_pubs'] for j in jobs] != [len(coeffs)] * 2:
        raise RuntimeError(f"jobs {[(j['label'], j['n_pubs']) for j in jobs]} vs {len(coeffs)} coefficients")
    if not jobs[0]['created'] < jobs[1]['created']:
        raise RuntimeError('label 0 is not the earlier job')

    n = int(meta['n_qubits']) // 2
    status = {}
    for label, half in ((0, 'alpha'), (1, 'beta')):
        arrays = dict(half=np.array(half), partition_label=np.int64(label),
                      qubits=np.arange(n) if label == 0 else np.arange(n, 2 * n),
                      job_id=np.array(jobs[label]['job_id']),
                      coefficients=np.array(coeffs),
                      coefficient_types=np.array([], dtype=str),
                      num_subexperiments=np.int64(len(coeffs)),
                      **half_arrays(raw, label, len(coeffs)))
        status[half] = write_npz(os.path.join(run_dir, f'{name}_raw_registers_{half}.npz'), arrays)

    parts = name.split('_')            # <shots>_<system>_<basis>_L<layers>_real_ibm_<backend>_dLUCJ
    signed = os.path.join(run_dir, name + '_signed_counts.npz')
    record = {
        'general_name': name,
        'method': 'dLUCJ',
        'system': parts[1],
        'basis': parts[2],
        'layers': int(parts[3][1:]),
        'device': 'real',
        'backend_name': jobs[0]['backend'],
        'num_orbitals': n,
        'original_shots': meta.get('original_shots'),
        'shots_per_subexperiment': meta.get('shots_per_subcircuit'),
        'number_of_subexperiments': len(coeffs),
        'qpd_num_samples': 1000,
        'sampling_overhead': meta.get('overhead'),
        'cuts': meta.get('cuts'),
        'coefficients': coeffs,
        'coefficient_types': None,
        'subcircuit_qubits': {'alpha (label 0)': list(range(n)), 'beta (label 1)': list(range(n, 2 * n))},
        'bitstring_layout': 'beta|alpha: alpha bits are the rightmost num_orbitals characters (ffsim order)',
        'batch_session_id': fetched['session_id'],
        'jobs': {'alpha': {'partition_label': 0, 'job_id': jobs[0]['job_id'], 'creation_date': jobs[0]['created']},
                 'beta': {'partition_label': 1, 'job_id': jobs[1]['job_id'], 'creation_date': jobs[1]['created']}},
        'alpha_beta_assignment': 'earlier-created job of the batch = alpha (RunDevice submits label 0 first)',
        'ibm_account_token_suffix': fetched.get('token_suffix'),
        'enable_measure_twirling': None,
        'package_versions': None,
        'dlucj_repo_commit': None,
        'status': 'completed',
        'source': 'reconstructed 2026-12-01 by experiments/export_dlucj_run_records.py from registers fetched '
                  "read-only from IBM (~/dLUCJ_qpd_raw/fetch.py) and this run's _meta.json",
        'files': {'raw_registers_alpha': f'{name}_raw_registers_alpha.npz',
                  'raw_registers_beta': f'{name}_raw_registers_beta.npz',
                  'signed_counts (SQD input)': f'{name}_signed_counts.npz' if os.path.exists(signed) else None,
                  'unsigned_counts (legacy, not for SQD)': f'{name}_counts.npz',
                  'transpile_meta': f'{name}_meta.json'},
    }
    status['job_metadata'] = write_json(os.path.join(run_dir, f'{name}_job_metadata.json'), record)
    return os.path.relpath(run_dir, REPO), status


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('filter', nargs='?', default='')
    ap.add_argument('--data', default=None, help='checkout whose experiments/ holds the run folders')
    args = ap.parse_args()
    if args.data:
        REPO = os.path.abspath(args.data)
    names = sorted(os.path.basename(p)[:-len('_qpdraw.npz')] for p in glob.glob(os.path.join(RAW, '*_qpdraw.npz')))
    names = [n for n in names if args.filter in n]
    n_ok = 0
    for name in names:
        try:
            d, st = process(name)
            n_ok += 1
            print('ok', name, d, st, flush=True)
        except Exception as e:
            print('FAIL', name, e, flush=True)
    print(f'{n_ok} of {len(names)} runs written', flush=True)
