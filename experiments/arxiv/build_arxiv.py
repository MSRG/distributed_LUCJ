"""Build the arXiv source package of the manuscript and SI from the Overleaf clone.

    python experiments/arxiv/build_arxiv.py [--overleaf ~/overleaf_dlucj] [--out ~/arxiv_dlucj]

Steps: copy the tracked Overleaf files to a temporary directory, build SI then MANUSCRIPT with latexmk (BibTeX
included, file recorder on), and keep only the files the two builds read plus the two .bbl files (arXiv uses a
.bbl named after its .tex and does not need the .bib). arXiv removes uploaded .aux files and advises against xr, so
the SI labels that MANUSCRIPT cites are written to SIlabels.tex (from SI.aux, without hyperlink anchors) and
\\myexternaldocument{SI} is replaced by \\input{SIlabels}. TeX comments are stripped (the % itself is kept, so
line-end % keeps its meaning). 00README.json declares MANUSCRIPT.tex then SI.tex as top-level files for pdflatex.
The package is then compiled again in a clean directory with pdflatex only (as arXiv does), the text of both PDFs
is compared with the latexmk build, and the zip plus a preview PDF (manuscript followed by SI) are written to --out.
Exits non-zero if a build fails, a reference is undefined, the texts differ, or a red author note (\\dnote) remains.
"""
import argparse, os, re, shutil, subprocess, sys, tempfile, zipfile

ap = argparse.ArgumentParser()
ap.add_argument('--overleaf', default=os.path.expanduser('~/overleaf_dlucj'))
ap.add_argument('--out', default=os.path.expanduser('~/arxiv_dlucj'))
args = ap.parse_args()
DOCS = ('MANUSCRIPT', 'SI')
work = tempfile.mkdtemp(prefix='arxiv_')
ref, pkg, test = (os.path.join(work, d) for d in ('ref', 'pkg', 'test'))


def run(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def check_log(d, name):
    log = open(os.path.join(d, name + '.log'), errors='replace').read()
    errs = len(re.findall(r'^! ', log, re.M))
    undef = len(re.findall(r'undefined', log, re.I))
    return errs, undef


def strip_comments(text):
    out = []
    for line in text.splitlines(keepends=True):
        for i, c in enumerate(line):
            if c == '%':
                k, n = i - 1, 0
                while k >= 0 and line[k] == '\\':
                    n += 1
                    k -= 1
                if n % 2 == 0:
                    line = line[:i] + '%\n'
                    break
        if line.strip() == '%' and out and out[-1].strip() == '%':
            continue
        out.append(line)
    return ''.join(out)


# 1. reference build from the tracked files
files = subprocess.run(['git', 'ls-files'], cwd=args.overleaf, capture_output=True, text=True, check=True).stdout.split('\n')
for f in filter(None, files):
    os.makedirs(os.path.join(ref, os.path.dirname(f)), exist_ok=True)
    shutil.copy2(os.path.join(args.overleaf, f), os.path.join(ref, f))
for f in os.listdir(ref):
    if f.endswith('.bbl'):
        os.remove(os.path.join(ref, f))
problems = []
for d in ('SI', 'MANUSCRIPT'):
    run(['latexmk', '-gg', '-pdf', '-recorder', '-interaction=nonstopmode', d + '.tex'], ref)
    e, u = check_log(ref, d)
    if e or u:
        problems.append(f'reference build of {d}: {e} errors, {u} undefined')

# 2. package: the files the builds read, minus .aux
used = set()
for d in DOCS:
    for line in open(os.path.join(ref, d + '.fls')):
        if line.startswith('INPUT '):
            p = line[6:].strip()
            if not p.startswith('/'):
                used.add(os.path.normpath(p))
used = sorted(p for p in used if not p.endswith('.aux'))
for p in used:
    os.makedirs(os.path.join(pkg, os.path.dirname(p)), exist_ok=True)
    shutil.copy2(os.path.join(ref, p), os.path.join(pkg, p))
lab = []
for line in open(os.path.join(ref, 'SI.aux')):
    m = re.match(r'\\newlabel\{([^}]*)\}\{\{(.*?)\}\{(.*?)\}\{(.*?)\}\{(.*?)\}\{(.*?)\}\}$', line.strip())
    if m:
        lab.append('\\newlabel{%s}{{%s}{%s}{%s}{}{}}' % m.groups()[:4])
with open(os.path.join(pkg, 'SIlabels.tex'), 'w') as fh:
    fh.write('% Labels of SI.tex (from SI.aux), so that MANUSCRIPT.tex can cite SI sections, tables and figures without xr.\n')
    fh.write('\n'.join(lab) + '\n')
ms = open(os.path.join(pkg, 'MANUSCRIPT.tex')).read()
assert ms.count('\\myexternaldocument{SI}') == 1
open(os.path.join(pkg, 'MANUSCRIPT.tex'), 'w').write(ms.replace('\\myexternaldocument{SI}', '\\input{SIlabels}'))
for p in used:
    if p.endswith('.tex'):
        fp = os.path.join(pkg, p)
        text = strip_comments(open(fp).read())
        open(fp, 'w').write(text)
with open(os.path.join(pkg, '00README.json'), 'w') as fh:
    fh.write('{\n  "process": { "compiler": "pdflatex" },\n  "sources": [\n'
             '    { "filename": "MANUSCRIPT.tex", "usage": "toplevel" },\n'
             '    { "filename": "SI.tex", "usage": "toplevel" }\n  ]\n}\n')

# 3. test as arXiv: pdflatex only, three passes, in a clean copy
shutil.copytree(pkg, test)
for d in DOCS:
    for _ in range(3):
        run(['pdflatex', '-interaction=nonstopmode', d + '.tex'], test)
    e, u = check_log(test, d)
    if e or u:
        problems.append(f'package build of {d}: {e} errors, {u} undefined')
    a = subprocess.run(['pdftotext', '-layout', os.path.join(ref, d + '.pdf'), '-'], capture_output=True, text=True).stdout
    b = subprocess.run(['pdftotext', '-layout', os.path.join(test, d + '.pdf'), '-'], capture_output=True, text=True).stdout
    if a != b:
        problems.append(f'{d}: package text differs from the reference build')
    if '??' in b:
        problems.append(f'{d}: "??" in the text')
for d in DOCS:
    src = open(os.path.join(pkg, d + '.tex')).read()
    for m in re.finditer(r'\\dnote\{([^}]*)\}', src):
        problems.append(f'{d}.tex still has the red note [{m.group(1)}]')

if any('build of' in x for x in problems):
    sys.exit('PROBLEMS (work directory kept: %s):\n  ' % work + '\n  '.join(problems))

# 4. outputs
os.makedirs(args.out, exist_ok=True)
zpath = os.path.join(args.out, 'dLUCJ_arXiv_source.zip')
with zipfile.ZipFile(zpath, 'w', zipfile.ZIP_DEFLATED) as z:
    for root, _, fs in os.walk(pkg):
        for f in sorted(fs):
            fp = os.path.join(root, f)
            z.write(fp, os.path.relpath(fp, pkg))
preview = os.path.join(args.out, 'dLUCJ_arXiv_preview.pdf')
subprocess.run(['pdfunite'] + [os.path.join(test, d + '.pdf') for d in DOCS] + [preview], check=True)
pages = [subprocess.run(['pdfinfo', os.path.join(test, d + '.pdf')], capture_output=True, text=True).stdout for d in DOCS]
pages = [re.search(r'Pages:\s+(\d+)', s).group(1) for s in pages]
print(f'wrote {zpath} ({os.path.getsize(zpath) / 1e6:.1f} MB, {len(used) + 2} files)')
print(f'wrote {preview} (manuscript {pages[0]} pages + SI {pages[1]} pages)')
shutil.rmtree(work)
if problems:
    print('PROBLEMS:\n  ' + '\n  '.join(problems))
    sys.exit(1)
print('package compiles with pdflatex alone, text identical to the latexmk build, no red notes')
