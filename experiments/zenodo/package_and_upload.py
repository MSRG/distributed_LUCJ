"""Pack the dLUCJ data into a few tar archives and upload them to the Zenodo draft of the data record.

    python experiments/zenodo/package_and_upload.py --plan            # list the archives and their sizes, write nothing
    python experiments/zenodo/package_and_upload.py --manifest        # write MANIFEST.tsv (every file, size, archive)
    python experiments/zenodo/package_and_upload.py --upload [names]  # build, upload and delete each archive in turn

The laptop has too little free disk to hold every archive at once, so each archive is built in STAGE, uploaded,
checked against the MD5 checksum Zenodo reports, and deleted before the next one is built. Archives already on the
draft with a matching size are skipped, so an interrupted run can simply be restarted.

Needs ZENODO_TOKEN (a personal token with deposit:write) in the environment. The script only adds files to the draft.
It never publishes. Publishing is done by hand on zenodo.org.
"""
import argparse
import hashlib
import os
import sys
import tarfile

import requests

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EXP = os.path.join(REPO, 'experiments')
RAW = os.path.expanduser('~/dLUCJ_qpd_raw')
STAGE = os.path.expanduser('~/zenodo_staging')
RECORD = '25500539'
API = 'https://zenodo.org/api'

CHAINS = ['H2', 'H10', 'H14', 'H16', 'H18', 'H26', 'H34', 'H42', 'H50']
ACENES = ['undecacene', 'dodecacene', 'icosacene', 'henicosacene']
SKIP_TOP = set(CHAINS + ACENES) | {
    # code, job scripts, logs, caches and backups that live in git or are not data
    '__pycache__', 'lineage', 'cluster_setup', 'fixed_scripts', 'stash_1000SamplesPerBatch', 'move', 'results',
    'narval', 'rorqual', 'fig5', 'GMJ_postprocess', 'GMJ_Figures', 'manuscript_figures', 'zenodo',
    'v2_jobs', 'v3_jobs', 'uniform_jobs', 'unsigned_jobs', 'samedevice_jobs', 'random_trillium',
    'bak_counts_20261028', 'bak_random_pp_20261028', 'random_control_prepatch_20261028',
    'manuscript_data', 'manuscript_tables', 'molecules', 'qpu_chip_calibration', 'duplicate_runs', 'noiseless_check',
}
DIATOMICS = sorted(d for d in os.listdir(EXP)
                   if os.path.isdir(os.path.join(EXP, d)) and d not in SKIP_TOP and not d.startswith('.'))


def archives():
    """name -> list of (path on disk, path inside the archive)."""
    a = {}
    for s in CHAINS + ACENES:
        a[f'{s}.tar'] = [(os.path.join(EXP, s), f'experiments/{s}')]
    a['diatomics.tar'] = [(os.path.join(EXP, d), f'experiments/{d}') for d in DIATOMICS]
    a['classical_data.tar'] = [(os.path.join(REPO, 'classical_data'), 'classical_data')]
    a['dlucj_qpd_raw.tar'] = [(RAW, 'dLUCJ_qpd_raw')]
    tables = [(os.path.join(EXP, d), f'experiments/{d}') for d in
              ('manuscript_data', 'manuscript_tables', 'molecules', 'qpu_chip_calibration', 'duplicate_runs',
               'noiseless_check')]
    tables += [(os.path.join(EXP, f), f'experiments/{f}') for f in sorted(os.listdir(EXP))
               if f.endswith(('.xlsx', '.csv')) and os.path.isfile(os.path.join(EXP, f))]
    a['tables_and_calibration.tar'] = tables
    return a


def walk(src, arc):
    if os.path.isfile(src):
        yield src, arc
        return
    for root, dirs, files in os.walk(src):
        dirs[:] = sorted(d for d in dirs if d not in ('__pycache__', '.ipynb_checkpoints'))
        for f in sorted(files):
            if f == '.DS_Store':
                continue
            p = os.path.join(root, f)
            yield p, os.path.join(arc, os.path.relpath(p, src))


def plan():
    total = 0
    for name, parts in archives().items():
        n = s = 0
        for p, _ in (x for src, arc in parts for x in walk(src, arc)):
            n += 1
            s += os.path.getsize(p)
        total += s
        print(f'{name:32s} {n:7d} files {s / 1e9:8.2f} GB')
    print(f'{"total":32s} {"":13s} {total / 1e9:8.2f} GB in {len(archives())} archives')


def manifest(path):
    with open(path, 'w') as fh:
        fh.write('archive\tpath\tbytes\n')
        for name, parts in archives().items():
            for p, a in (x for src, arc in parts for x in walk(src, arc)):
                fh.write(f'{name}\t{a}\t{os.path.getsize(p)}\n')
    print('wrote', path)


def build(name, parts):
    os.makedirs(STAGE, exist_ok=True)
    out = os.path.join(STAGE, name)
    with tarfile.open(out, 'w', format=tarfile.PAX_FORMAT) as tf:
        for p, a in (x for src, arc in parts for x in walk(src, arc)):
            tf.add(p, arcname=a, recursive=False)
    return out


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def session():
    tok = os.environ.get('ZENODO_TOKEN')
    if not tok:
        sys.exit('ZENODO_TOKEN is not set')
    s = requests.Session()
    s.headers['Authorization'] = f'Bearer {tok}'
    return s


def on_draft(s):
    r = s.get(f'{API}/records/{RECORD}/draft/files')
    r.raise_for_status()
    return {e['key']: e for e in r.json().get('entries', [])}


def upload_file(s, path, key):
    r = s.post(f'{API}/records/{RECORD}/draft/files', json=[{'key': key}])
    r.raise_for_status()
    with open(path, 'rb') as fh:
        r = s.put(f'{API}/records/{RECORD}/draft/files/{key}/content', data=fh,
                  headers={'Content-Type': 'application/octet-stream',
                           'Content-Length': str(os.path.getsize(path))})
    r.raise_for_status()
    r = s.post(f'{API}/records/{RECORD}/draft/files/{key}/commit')
    r.raise_for_status()
    return r.json()


def upload(names, extra):
    s = session()
    have = on_draft(s)
    todo = archives()
    if names:
        todo = {k: v for k, v in todo.items() if k in names}
    for path in extra:  # README.md, MANIFEST.tsv
        key = os.path.basename(path)
        if key in have:
            s.delete(f'{API}/records/{RECORD}/draft/files/{key}').raise_for_status()
        e = upload_file(s, path, key)
        print('uploaded', key, e.get('checksum'))
    for name, parts in todo.items():
        size = sum(os.path.getsize(p) for p, _ in (x for src, arc in parts for x in walk(src, arc)))
        if name in have and have[name].get('status') == 'completed' and have[name].get('size', 0) >= size:
            print('skip', name, '(already on the draft)')
            continue
        if name in have:
            s.delete(f'{API}/records/{RECORD}/draft/files/{name}').raise_for_status()
        out = build(name, parts)
        local = md5(out)
        e = upload_file(s, out, name)
        remote = (e.get('checksum') or '').replace('md5:', '')
        if remote != local:
            sys.exit(f'{name}: checksum mismatch, local {local} remote {remote}; archive kept at {out}')
        print(f'uploaded {name} {os.path.getsize(out) / 1e9:.2f} GB md5 {local}', flush=True)
        os.remove(out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--plan', action='store_true')
    ap.add_argument('--manifest', action='store_true')
    ap.add_argument('--upload', nargs='*')
    args = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    if args.plan:
        plan()
    if args.manifest:
        manifest(os.path.join(here, 'MANIFEST.tsv'))
    if args.upload is not None:
        upload(args.upload, [os.path.join(here, 'README.md'), os.path.join(here, 'MANIFEST.tsv')])
