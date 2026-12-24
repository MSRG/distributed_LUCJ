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
    'narval', 'rorqual', 'fig5', 'GMJ_postprocess', 'GMJ_Figures', 'manuscript_figures', 'zenodo', 'arxiv',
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
    path = os.path.expanduser('~/.zenodo_token')
    if not tok and os.path.exists(path):
        tok = open(path).read().strip()
    if not tok:
        sys.exit('set ZENODO_TOKEN or write the token to ~/.zenodo_token')
    s = requests.Session()
    s.headers['Authorization'] = f'Bearer {tok}'
    return s


PART = 1 << 30          # archives above SPLIT are uploaded as 1 GiB parts <name>.partNN (cat them back together)
SPLIT = 2 * PART
TIMEOUT = (60, 900)     # connect, read


def on_draft(s):
    r = s.get(f'{API}/records/{RECORD}/draft/files', timeout=TIMEOUT)
    r.raise_for_status()
    return {e['key']: e for e in r.json().get('entries', [])}


class Slice:
    """Read-only view of bytes [start, start+length) of a file, for uploading one part without copying it."""
    def __init__(self, path, start, length):
        self.fh = open(path, 'rb')
        self.fh.seek(start)
        self.left = length

    def read(self, n=-1):
        if self.left <= 0:
            return b''
        n = self.left if n is None or n < 0 else min(n, self.left)
        b = self.fh.read(n)
        self.left -= len(b)
        return b

    def close(self):
        self.fh.close()


def md5_range(path, start, length):
    h = hashlib.md5()
    sl = Slice(path, start, length)
    for b in iter(lambda: sl.read(1 << 24), b''):
        h.update(b)
    sl.close()
    return h.hexdigest()


def upload_range(s, path, key, start, length, tries=6):
    """Upload bytes [start, start+length) of path as draft file key, with retries. Zenodo answers 5xx and the
    network drops long uploads intermittently. After a failure the draft entry is checked, accepted if it
    completed with the right size and checksum, and otherwise deleted and uploaded again."""
    import time
    local = md5_range(path, start, length)
    for k in range(tries):
        try:
            e = _upload_once(s, path, key, start, length)
        except (requests.RequestException, OSError) as err:
            print(f'  {key}: attempt {k + 1} failed ({str(err)[:160]})', flush=True)
            time.sleep(min(60 * (k + 1), 300))
            try:
                e = on_draft(s).get(key)
            except requests.RequestException:
                continue
            if not (e and e.get('status') == 'completed' and e.get('size') == length):
                if e:
                    try:
                        s.delete(f'{API}/records/{RECORD}/draft/files/{key}', timeout=TIMEOUT)
                    except requests.RequestException:
                        pass
                continue
        remote = (e.get('checksum') or '').replace('md5:', '')
        if remote == local:
            return local
        print(f'  {key}: checksum mismatch (local {local}, remote {remote}), uploading again', flush=True)
        s.delete(f'{API}/records/{RECORD}/draft/files/{key}', timeout=TIMEOUT)
    raise RuntimeError(f'{key}: upload failed {tries} times')


def _upload_once(s, path, key, start, length):
    r = s.post(f'{API}/records/{RECORD}/draft/files', json=[{'key': key}], timeout=TIMEOUT)
    if r.status_code == 400 and 'already exists' in r.text:
        s.delete(f'{API}/records/{RECORD}/draft/files/{key}', timeout=TIMEOUT).raise_for_status()
        r = s.post(f'{API}/records/{RECORD}/draft/files', json=[{'key': key}], timeout=TIMEOUT)
    r.raise_for_status()
    body = Slice(path, start, length)
    try:
        r = s.put(f'{API}/records/{RECORD}/draft/files/{key}/content', data=body, timeout=TIMEOUT,
                  headers={'Content-Type': 'application/octet-stream', 'Content-Length': str(length)})
    finally:
        body.close()
    r.raise_for_status()
    r = s.post(f'{API}/records/{RECORD}/draft/files/{key}/commit', timeout=TIMEOUT)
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
        if key in have and (have[key].get('checksum') or '').replace('md5:', '') == md5(path):
            continue
        print('uploaded', key, upload_range(s, path, key, 0, os.path.getsize(path)), flush=True)
    sums = os.path.join(STAGE, 'archive_md5.txt')
    for name, parts in todo.items():
        size = sum(os.path.getsize(p) for p, _ in (x for src, arc in parts for x in walk(src, arc)))
        if name in have and have[name].get('status') == 'completed' and have[name].get('size', 0) >= size:
            print('skip', name, '(already on the draft)', flush=True)
            continue
        done = open(sums).read().split() if os.path.exists(sums) else []
        if name in done and f'{name}.part00' in have:
            print('skip', name, '(all parts already on the draft)', flush=True)
            continue
        out = os.path.join(STAGE, name)
        if not (os.path.exists(out) and os.path.getsize(out) >= size):
            out = build(name, parts)
        total = os.path.getsize(out)
        if total <= SPLIT:
            upload_range(s, out, name, 0, total)
        else:
            for i, start in enumerate(range(0, total, PART)):
                key, length = f'{name}.part{i:02d}', min(PART, total - start)
                e = have.get(key)
                if e and e.get('status') == 'completed' and e.get('size') == length \
                        and (e.get('checksum') or '').replace('md5:', '') == md5_range(out, start, length):
                    continue
                upload_range(s, out, key, start, length)
                print(f'  {key} done', flush=True)
        full = md5(out)
        with open(sums, 'a') as fh:
            fh.write(f'{full}  {name}\n')
        print(f'uploaded {name} {total / 1e9:.2f} GB md5 {full}', flush=True)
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
