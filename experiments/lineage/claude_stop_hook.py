#!/usr/bin/env python3
"""Claude Code Stop hook: run verify_numbers.py when manuscript numbers may have changed, and block if they disagree.

Registered in ~/.claude/settings.json (hooks.Stop). Does nothing outside the distributed_LUCJ repo or its worktrees.
It runs only when the fingerprint of the generated outputs, fact_checks.py and the Overleaf clone's MANUSCRIPT/SI/
preambles differs from the last clean run, so unrelated turns cost a few milliseconds.
On problems it blocks the stop once (Claude has to address them); on the follow-up stop it only warns, so it never loops.
"""
import glob
import hashlib
import json
import os
import subprocess
import sys

REPO_NAME = 'distributed_LUCJ'
OVERLEAF = os.path.expanduser('~/overleaf_dlucj')


def main():
    try:
        inp = json.load(sys.stdin)
    except Exception:  # noqa: BLE001
        inp = {}
    cwd = inp.get('cwd') or os.getcwd()
    r = subprocess.run(['git', '-C', cwd, 'rev-parse', '--show-toplevel', '--git-common-dir'], capture_output=True, text=True)
    if r.returncode:
        return
    top, common = r.stdout.split('\n')[:2]
    common = os.path.join(top, common) if not os.path.isabs(common) else common
    if os.path.basename(os.path.dirname(os.path.abspath(common))) != REPO_NAME:
        return
    verifier = os.path.join(top, 'experiments', 'lineage', 'verify_numbers.py')
    if not os.path.exists(verifier) or not os.path.isdir(OVERLEAF):
        return

    files = sorted(glob.glob(os.path.join(top, 'experiments', 'manuscript_tables', '*.tex')))
    files += [os.path.join(top, 'experiments', 'lineage', f) for f in ('fact_checks.py', 'verify_numbers.py')]
    files += [os.path.join(OVERLEAF, f) for f in ('MANUSCRIPT.tex', 'SI.tex', 'shared/preamble_main.tex', 'shared/preamble_si.tex')]
    h = hashlib.sha256()
    for f in files:
        if os.path.exists(f):
            h.update(f.encode())
            with open(f, 'rb') as fh:
                h.update(fh.read())
    fp = h.hexdigest()
    stamp = os.path.join(common, 'verify_numbers.ok')
    if os.path.exists(stamp) and open(stamp).read().strip() == fp:
        return

    v = subprocess.run([sys.executable, verifier, '-q'], cwd=top, capture_output=True, text=True, timeout=120)
    if v.returncode == 0:
        with open(stamp, 'w') as fh:
            fh.write(fp)
        return
    out = (v.stdout + v.stderr).strip()
    lines = out.splitlines()
    if len(lines) > 40:
        out = '\n'.join(lines[:40] + [f'... {len(lines) - 40} more lines; run the verifier to see all'])
    msg = ('verify_numbers.py found disagreements between the repo outputs and the Overleaf manuscript '
           f'({OVERLEAF}). Fix the manuscript or regenerate the outputs; do not report numbers as checked until it '
           'exits 0 (python experiments/lineage/verify_numbers.py). If fixing a mismatch needs a decision from the user '
           '(a definition, a selection rule, which value is right), ask the user instead of choosing; this hook only '
           'reports, it does not authorize changes.\n' + out)
    if inp.get('stop_hook_active'):
        print(json.dumps({'systemMessage': msg}))
    else:
        print(json.dumps({'decision': 'block', 'reason': msg}))


if __name__ == '__main__':
    main()
