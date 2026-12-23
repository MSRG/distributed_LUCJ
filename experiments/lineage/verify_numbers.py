"""Check that the numbers in the Overleaf manuscript match what the repo's code produces.

    python experiments/lineage/verify_numbers.py                 # compare repo outputs with the local Overleaf clone
    python experiments/lineage/verify_numbers.py --pull          # git pull the Overleaf clone first
    python experiments/lineage/verify_numbers.py --regen         # rerun the fast generators first, fail if their outputs change
                                                                 # (manuscript_numbers, resource_scaling_tables, manuscript_numbers_text)
    python experiments/lineage/verify_numbers.py --regen-all     # also rerun circuit_tables.py and sector_diagnostics.py (slow)

Exit code 0 when everything agrees, 1 otherwise. What it checks:
  1. regen (optional): rerunning the generators reproduces the committed numbers.tex, macros.tex and tab_*.tex exactly,
     so the committed outputs are not stale relative to the code and data.
  2. macros: every \\newcommand in experiments/manuscript_tables/{numbers,macros,numbers_text}.tex is defined with the same value in
     both shared/preamble_main.tex and shared/preamble_si.tex on Overleaf, and the two preambles agree with each other.
  3. tables: every data row (between \\midrule and \\bottomrule) of each generated tab_*.tex appears verbatim
     (whitespace-normalised) in SI.tex or MANUSCRIPT.tex.
  4. claims: each hand-typed number registered in fact_checks.py is present in the manuscript text and equals the
     value recomputed from its source file.

This is separate from build_lineage.py --check, which compares the hand-written map with the code but not values.
"""
import argparse
import os
import re
import runpy
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
EXP = os.path.join(ROOT, 'experiments')
TABLES = os.environ.get('VERIFY_TABLES', os.path.join(EXP, 'manuscript_tables'))
DEFAULT_OVERLEAF = os.path.expanduser('~/overleaf_dlucj')

FAST_GENERATORS = ['manuscript_numbers.py', 'resource_scaling_tables.py', 'manuscript_numbers_text.py']
SLOW_GENERATORS = ['circuit_tables.py', 'sector_diagnostics.py']

# Generated tables and where their rows must appear. 'skip' = not compared, with the reason.
TABLE_RULES = {
    # tab_diatomic_circuits.tex was skipped until 2026-12-22 (hand-edited copy on Overleaf); circuit_tables.py now writes the
    # maxima over the QPD subexperiments and all 280 rows match Overleaf, so it is compared like every other table.
}


def read(path):
    with open(path, encoding='utf-8') as f:
        return f.read()


def strip_comments(tex):
    return re.sub(r'(?<!\\)%.*', '', tex)


def parse_macros(tex):
    """\\newcommand{\\name}{value} (or \\renewcommand) with balanced braces in the value -> {name: value}."""
    out = {}
    tex = strip_comments(tex)
    for m in re.finditer(r'\\(?:re)?newcommand\*?\s*\{?\\([A-Za-z]+)\}?\s*(?:\[\d\])?\s*\{', tex):
        i, depth = m.end(), 1
        while i < len(tex) and depth:
            depth += {'{': 1, '}': -1}.get(tex[i], 0)
            i += 1
        out[m.group(1)] = tex[m.end():i - 1].strip()
    return out


def norm(s):
    return re.sub(r'\s+', ' ', s).strip()


def data_rows(tex):
    """Data rows of a tabular/longtable: every row with '&' that is not a header (a row after \\toprule or directly
    followed by \\midrule/\\cmidrule), including the repeated longtable heads."""
    tex = strip_comments(tex)
    tex = re.sub(r'\\caption\{.*?\}\s*(\\label\{[^}]*\})?\s*\\\\', '', tex, flags=re.S)
    parts = re.split(r'\\\\', tex)
    rows = []
    for k, r in enumerate(parts[:-1]):
        nxt = parts[k + 1].lstrip()
        if '\\toprule' in r or re.match(r'\\(midrule|cmidrule|endhead|endfirsthead)', nxt):
            continue                                            # column header
        r = re.sub(r'\\(toprule|midrule|bottomrule|hline|endhead|endfirsthead|endfoot|endlastfoot|cmidrule(\([^)]*\))?\{[^}]*\}|addlinespace(\[[^]]*\])?)', '', r)
        r = norm(r)
        if '&' in r and not r.startswith('\\multicolumn'):
            rows.append(r)
    return rows


def git_status(paths):
    r = subprocess.run(['git', 'status', '--porcelain', '--'] + paths, cwd=ROOT, capture_output=True, text=True)
    return [l for l in r.stdout.splitlines() if l.strip()]


def check_regen(slow):
    gens = FAST_GENERATORS + (SLOW_GENERATORS if slow else [])
    dirty = git_status(['experiments/manuscript_tables'])
    if dirty:
        return [f'regen: manuscript_tables already has uncommitted changes, commit or discard them first: {dirty}']
    probs = []
    for g in gens:
        r = subprocess.run([sys.executable, g], cwd=EXP, capture_output=True, text=True)
        if r.returncode:
            probs.append(f'regen: {g} failed (exit {r.returncode}): {r.stderr.strip().splitlines()[-1:]}')
    changed = git_status(['experiments/manuscript_tables'])
    for c in changed:
        probs.append(f'regen: rerunning the generators changed {c[3:]} (committed output was stale; see git diff)')
    return probs


def check_macros(ov):
    repo = {}
    for f in ('numbers.tex', 'macros.tex', 'numbers_text.tex'):
        for k, v in parse_macros(read(os.path.join(TABLES, f))).items():
            repo[k] = (v, f)
    docs = {'preamble_main.tex': 'MANUSCRIPT.tex', 'preamble_si.tex': 'SI.tex'}
    pre = {p: parse_macros(read(os.path.join(ov, 'shared', p))) for p in docs}
    body = {p: strip_comments(read(os.path.join(ov, d))) for p, d in docs.items()}
    probs, unused = [], []
    for k, (v, f) in sorted(repo.items()):
        used_any = False
        for p, defs in pre.items():
            used = re.search(r'\\' + k + r'(?![A-Za-z])', body[p]) is not None
            used_any |= used
            if k in defs and norm(defs[k]) != norm(v):
                probs.append(f'macro \\{k}: {f} has {v!r}, Overleaf {p} has {defs[k]!r}')
            elif k not in defs and used:
                probs.append(f'macro \\{k}: used in {docs[p]} but not defined in Overleaf {p} ({f} has {v!r})')
            if used and re.search(r'dnote|pending|TODO|\?\?', v):
                probs.append(f'macro \\{k}: placeholder value {v!r} is used in {docs[p]}')
        if not used_any:
            unused.append(k)
    a, b = pre['preamble_main.tex'], pre['preamble_si.tex']
    for k in sorted(set(a) & set(b)):
        if k not in repo and norm(a[k]) != norm(b[k]):
            probs.append(f'macro \\{k}: preamble_main has {a[k]!r}, preamble_si has {b[k]!r}')
    return probs, len(repo), unused


def check_tables(ov):
    doc = norm(strip_comments(read(os.path.join(ov, 'SI.tex')) + '\n' + read(os.path.join(ov, 'MANUSCRIPT.tex'))))
    probs, info, n = [], [], 0
    for f in sorted(os.listdir(TABLES)):
        if not (f.startswith('tab_') and f.endswith('.tex')):
            continue
        rule = TABLE_RULES.get(f, '')
        if rule.startswith('skip'):
            info.append(f'table {f}: {rule}')
            continue
        rows = data_rows(read(os.path.join(TABLES, f)))
        missing = [r for r in rows if r not in doc]
        n += len(rows)
        if not rows:
            probs.append(f'table {f}: no data rows found (parser problem)')
        elif len(missing) == len(rows):
            probs.append(f'table {f}: none of its {len(rows)} rows are in SI.tex or MANUSCRIPT.tex (fully stale, or add it to TABLE_RULES as skip)')
        else:
            probs += [f'table {f}: row not on Overleaf: {r}' for r in missing]
    return probs, info, n


def check_claims(ov):
    path = os.path.join(HERE, 'fact_checks.py')
    if not os.path.exists(path):
        return [], 0
    text = norm(strip_comments(read(os.path.join(ov, 'MANUSCRIPT.tex')) + '\n' + read(os.path.join(ov, 'SI.tex'))))
    claims = runpy.run_path(path)['CLAIMS']
    probs = []
    cwd = os.getcwd()
    os.chdir(EXP)
    try:
        for c in claims:
            try:
                value = c['compute']()
            except Exception as e:  # noqa: BLE001 - report any failure to recompute as a problem
                probs.append(f"claim {c['id']}: could not recompute from {c['source']}: {e!r}")
                continue
            expected = c['text'].format(value=value)
            if expected not in text:
                probs.append(f"claim {c['id']}: expected {expected!r} in the manuscript (from {c['source']}), not found")
    finally:
        os.chdir(cwd)
    return probs, len(claims)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--overleaf', default=DEFAULT_OVERLEAF, help='local clone of the Overleaf project (default ~/overleaf_dlucj)')
    ap.add_argument('--pull', action='store_true', help='git pull the Overleaf clone first')
    ap.add_argument('--regen', action='store_true', help='rerun the fast generators and fail if their outputs change')
    ap.add_argument('--regen-all', action='store_true', help='also rerun the slow generators')
    ap.add_argument('-q', '--quiet', action='store_true', help='print problems only')
    a = ap.parse_args()

    if not os.path.isdir(a.overleaf):
        sys.exit(f'Overleaf clone not found at {a.overleaf}; pass --overleaf')
    if a.pull:
        subprocess.run(['git', 'pull', '-q'], cwd=a.overleaf, check=True)
    head = subprocess.run(['git', 'log', '-1', '--format=%h %s'], cwd=a.overleaf, capture_output=True, text=True).stdout.strip()

    probs = []
    if a.regen or a.regen_all:
        probs += check_regen(a.regen_all)
    p, nm, unused = check_macros(a.overleaf)
    probs += p
    p, info, nr = check_tables(a.overleaf)
    probs += p
    p, nc = check_claims(a.overleaf)
    probs += p

    if not a.quiet:
        print(f'Overleaf clone: {a.overleaf} @ {head}')
        print(f'checked {nm} macros, {nr} table rows, {nc} registered claims'
              + (', regenerated outputs' if (a.regen or a.regen_all) else ''))
        if unused:
            print(f'  note: {len(unused)} generated macros are not used in MANUSCRIPT.tex or SI.tex: ' + ' '.join('\\' + u for u in unused))
        for i in info:
            print('  note:', i)
    for x in probs:
        print('PROBLEM:', x)
    if not a.quiet or probs:
        print(f'{len(probs)} problem(s)')
    sys.exit(1 if probs else 0)


if __name__ == '__main__':
    main()
