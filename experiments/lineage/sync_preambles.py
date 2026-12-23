"""Write the generated number macros into both Overleaf preambles (instead of pasting them by hand).

    python experiments/lineage/sync_preambles.py                    # update ~/overleaf_dlucj/shared/preamble_{main,si}.tex
    python experiments/lineage/sync_preambles.py --drop A B ...     # also delete the \\newcommand lines of macros A, B, ...

The macros of experiments/manuscript_tables/{numbers,macros,numbers_text}.tex go between the markers
"% >>> generated number macros" and "% <<< generated number macros" in each preamble. On the first run (no markers yet)
every existing \\newcommand of a generated macro is deleted and the block goes where the first of them was. A
hand-written definition of a generated macro outside the block is always deleted, so each macro is defined once.
Commit and push the Overleaf clone yourself afterwards, then run verify_numbers.py.
"""
import argparse
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.path.join(os.path.dirname(HERE), 'manuscript_tables')
FILES = ('numbers.tex', 'macros.tex', 'numbers_text.tex')
BEGIN = '% >>> generated number macros (experiments/lineage/sync_preambles.py; do not edit by hand)'
END = '% <<< generated number macros'
DEF = re.compile(r'^\\(?:re)?newcommand\*?\{\\([A-Za-z]+)\}')


def block(tables=TABLES):
    lines, names = [BEGIN], set()
    for f in FILES:
        lines.append(f'% {f}')
        for l in open(os.path.join(tables, f)):
            m = DEF.match(l)
            if m:
                names.add(m.group(1))
                lines.append(l.rstrip('\n'))
    return lines + [END], names


def sync(path, new, names, drop):
    old = open(path).read().split('\n')
    if BEGIN in old:
        i, j = old.index(BEGIN), old.index(END)
        old = old[:i] + ['@@BLOCK@@'] + old[j + 1:]
    out, removed = [], []
    for l in old:
        m = DEF.match(l)
        if m and (m.group(1) in names or m.group(1) in drop):
            removed.append(m.group(1))
            if '@@BLOCK@@' not in old and '@@BLOCK@@' not in out:
                out.append('@@BLOCK@@')
            continue
        out.append(l)
    if '@@BLOCK@@' not in out:
        raise SystemExit(f'{path}: no generated macro and no marker found; add the markers by hand first')
    k = out.index('@@BLOCK@@')
    out = out[:k] + new + out[k + 1:]
    open(path, 'w').write('\n'.join(out))
    return removed


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--overleaf', default=os.path.expanduser('~/overleaf_dlucj'))
    ap.add_argument('--tables', default=TABLES, help='folder with the generated macro files (default experiments/manuscript_tables)')
    ap.add_argument('--drop', nargs='*', default=[], help='stale macros whose definitions are deleted')
    a = ap.parse_args()
    new, names = block(a.tables)
    for p in ('preamble_main.tex', 'preamble_si.tex'):
        removed = sync(os.path.join(a.overleaf, 'shared', p), new, names, set(a.drop))
        gone = sorted(set(removed) - names)
        print(f'{p}: block of {len(names)} macros written; dropped {len(gone)}: {" ".join(gone)}')


if __name__ == '__main__':
    main()
