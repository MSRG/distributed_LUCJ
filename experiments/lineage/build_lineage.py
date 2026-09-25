"""Build the manuscript lineage dashboard, experiments/lineage/lineage.html.

    python experiments/lineage/build_lineage.py            # rebuild once, then open lineage.html in a browser
    python experiments/lineage/build_lineage.py --serve    # rebuild on every change; http://localhost:8765/lineage.html reloads itself
    python experiments/lineage/build_lineage.py --check    # list where lineage_notes.py and the code disagree; exit 1 if they do

The map has two sources:
  * lineage_notes.py, written by hand: manuscript items, what is pasted by hand or hard-coded, which function makes which file.
  * a scan of the scripts and notebooks (experiments/, classical_data/, dlucj/) for file names they read or write and for
    local imports. The scan keeps line numbers current, confirms the hand-written edges, adds dependencies the notes
    do not mention (dashed), and flags hand-written edges it can no longer find in the code.
"""
import argparse
import ast
import glob
import hashlib
import http.server
import json
import os
import re
import runpy
import subprocess
import sys
import threading
import time
from datetime import datetime
from functools import partial

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
NOTES = os.path.join(HERE, 'lineage_notes.py')
TEMPLATE = os.path.join(HERE, 'template.html')
OUT_HTML = os.path.join(HERE, 'lineage.html')
OUT_VERSION = os.path.join(HERE, 'version.txt')

SCAN = ['experiments/*.py', 'experiments/*.ipynb', 'experiments/molecules/*/*.py', 'experiments/molecules/*/*.ipynb',
        'classical_data/*.py', 'classical_data/*.ipynb', 'classical_data/*/*.py', 'classical_data/*/*.ipynb', 'dlucj/*.py']
SKIP = re.compile(r'_post_process\.py$|/v2rdm_test/|\.bak$|^experiments/lineage/')
FILE_RE = re.compile(r'\.(csv|xlsx|npz|json|txt|tex|png|pdf|svg|h5|molden)$|FCIDUMP$')
WRITE_RE = re.compile(r"to_csv|to_excel|savez|json\.dump|savefig|\.write\(|['\"]wb?['\"]|from_mcscf|\bsave\(fig")
CODE_TYPES = {'script', 'nb', 'lib', 'mem'}


# ------------------------------------------------------------------------------------------------ scanning
def source_files():
    out = set()
    for pat in SCAN:
        for f in glob.glob(os.path.join(ROOT, pat)):
            rel = os.path.relpath(f, ROOT)
            if not SKIP.search(rel):
                out.add(rel)
    return sorted(out)


def notebook_code(path):
    try:
        nb = json.load(open(path))
    except Exception:
        return ''
    cells = [''.join(c.get('source', '')) for c in nb.get('cells', []) if c.get('cell_type') == 'code']
    lines = '\n'.join(cells).split('\n')
    return '\n'.join('' if l.lstrip().startswith(('%', '!')) else l for l in lines)


def normalize(lit):
    """File-name literal -> comparable pattern: {expr} -> *, leading ./ and ../ dropped. None if it is not a file name."""
    s = lit
    while True:
        t = re.sub(r'\{[^{}]*\}', '*', s)
        if t == s:
            break
        s = t
    s = re.sub(r'^(\.\.?/)+', '', s.replace('\\', '/'))
    s = re.sub(r'\*+', '*', s)
    base = s.rsplit('/', 1)[-1]
    if not FILE_RE.search(s) or ' ' in s or base[:1] in ('.', '_') or len(base) < 5:
        return None
    return s


def py_literals(text):
    """[(line, literal, is_write)] for every string in the code, docstrings excluded; f-strings rebuilt with {…}."""
    tree = ast.parse(text)
    lines = text.split('\n')
    skip = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            b = node.body[0]
            if isinstance(b, ast.Expr) and isinstance(b.value, ast.Constant) and isinstance(b.value.value, str):
                skip.add(id(b.value))
        if isinstance(node, ast.JoinedStr):
            for v in node.values:
                skip.add(id(v))
    out = []
    for node in ast.walk(tree):
        if id(node) in skip:
            continue
        s = None
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            s = node.value
        elif isinstance(node, ast.JoinedStr):
            s = ''.join(v.value if isinstance(v, ast.Constant) else '{}' for v in node.values)
        elif isinstance(node, ast.Call) and len(node.args) >= 2 and isinstance(node.args[1], ast.Constant) and isinstance(node.args[1].value, str) \
                and getattr(node.func, 'attr', getattr(node.func, 'id', None)) == 'save':          # uoft_style.save(fig, 'name') -> name.pdf
            out.append((node.lineno, node.args[1].value + '.pdf', True))
            continue
        if s is None:
            continue
        line = lines[node.lineno - 1] if node.lineno <= len(lines) else ''
        if 'print(' in line:
            continue
        out.append((node.lineno, s, bool(WRITE_RE.search(line))))
    return out


STR_RE = re.compile(r"""(?:[rRbBuUfF]{0,2})(['"])((?:\\.|(?!\1).)*?)\1""")


def text_literals(text):
    out = []
    for i, line in enumerate(text.split('\n'), 1):
        code = line.split('#', 1)[0] if '#' in line and not re.search(r"['\"][^'\"]*#", line) else line
        if 'print(' in code:
            continue
        for m in STR_RE.finditer(code):
            out.append((i, m.group(2), bool(WRITE_RE.search(code))))
    return out


def py_functions(text):
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return {}
    return {n.name: (n.lineno, n.end_lineno) for n in tree.body if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}


def py_imports(text, is_nb):
    """[(module, [names used to refer to it])]"""
    out = []
    if not is_nb:
        try:
            tree = ast.parse(text)
        except SyntaxError:
            tree = None
        if tree is not None:
            for n in ast.walk(tree):
                if isinstance(n, ast.Import):
                    for a in n.names:
                        out.append((a.name, [a.asname or a.name]))
                elif isinstance(n, ast.ImportFrom) and n.module and not n.level:
                    out.append((n.module, [a.asname or a.name for a in n.names]))
            return out
    for m in re.finditer(r'^\s*from\s+([\w.]+)\s+import\s+([\w, ()*]+)|^\s*import\s+([\w.]+)(?:\s+as\s+(\w+))?', text, re.M):
        if m.group(1):
            out.append((m.group(1), [x.strip() for x in m.group(2).replace('(', '').replace(')', '').split(',') if x.strip()]))
        else:
            out.append((m.group(3), [m.group(4) or m.group(3)]))
    return out


def module_file(mod, files):
    """Repo file of a local module name, else None."""
    cand = [mod.replace('.', '/') + '.py', 'experiments/' + mod + '.py', 'classical_data/' + mod + '.py']
    for c in cand:
        if c in files:
            return c
    return None


def sanitize(s):
    return re.sub(r'[^A-Za-z0-9_.-]', '_', s.replace('*', 'x'))[:80]


def path_globs(path):
    """The shown path of a file node ('<name>/L{1,3}/[80000_]x_<basis>.npz, y.csv') as plain globs with * wildcards."""
    out = []
    for p in path.split(', '):
        p = re.sub(r'<[^>]*>|\[[^\]]*\]', '*', p)
        alts = [p]
        while any('{' in a for a in alts):
            nxt = []
            for a in alts:
                m = re.search(r'\{([^{}]*)\}', a)
                nxt += [a[:m.start()] + o + a[m.end():] for o in m.group(1).split(',')] if m else [a]
            alts = nxt
        out += [re.sub(r'\*+', '*', a) for a in alts]
    return out


def globs_overlap(p, q):
    """True if some file name matches both glob patterns (only * wildcards)."""
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def ok(i, j):
        if i == len(p) and j == len(q):
            return True
        if i < len(p) and p[i] == '*' and (ok(i + 1, j) or (j < len(q) and ok(i, j + 1))):
            return True
        if j < len(q) and q[j] == '*' and (ok(i, j + 1) or (i < len(p) and ok(i + 1, j))):
            return True
        return i < len(p) and j < len(q) and p[i] == q[j] and ok(i + 1, j + 1)
    return ok(0, 0)


def literal_fits(lit, glob_):
    """Does a code literal plausibly name a file of this node? Literal without a directory: compare base names."""
    if '/' not in lit:
        return globs_overlap(lit, glob_.rsplit('/', 1)[-1])
    return globs_overlap(lit if lit.startswith('*') else '*' + lit, glob_ if glob_.startswith('*') else '*/' + glob_)


# ------------------------------------------------------------------------------------------------ build
def build():
    notes = runpy.run_path(NOTES)
    nodes = [dict(n) for n in notes['NODES']]
    by = {n['id']: n for n in nodes}
    split = lambda s: [tuple(x.split()) for x in re.split(r'[;\n]', s) if x.strip()]
    curated = split(notes['EDGES'])
    indirect = set(split(notes.get('INDIRECT', '')))
    enotes = {tuple(k.split()): v for k, v in notes.get('EDGE_NOTES', {}).items()}
    ignore_new = [(c, rx) for c, rx, _why in notes.get('IGNORE_NEW', [])]
    problems = []
    for a, b in curated:
        for x in (a, b):
            if x not in by:
                problems.append(dict(kind='notes', text=f'EDGES names an unknown node "{x}"', node=None))
    curated = [(a, b) for a, b in curated if a in by and b in by]

    files = source_files()
    fileset = set(files)
    matchers = [(n['id'], re.compile(n['match'])) for n in nodes if n.get('match')]

    file_globs = [(n['id'], path_globs(n['path'])) for n in nodes if n['t'] in ('raw', 'data', 'out', 'param') and n.get('path')]

    def file_node(norm):
        """Node id for a literal, or a set of ids when a generic pattern fits several per-run file families."""
        for nid, rx in matchers:
            if rx.search(norm):
                return nid
        fits = {nid for nid, gs in file_globs if any(literal_fits(norm, g) for g in gs)}
        if len(fits) == 1:
            return fits.pop()
        if fits:
            return fits
        nid = 'f_' + sanitize(norm)
        if nid not in by:
            by[nid] = dict(id=nid, t='raw' if '*' in norm else 'data', label=norm.rsplit('/', 1)[-1], path=norm, auto=1,
                           desc='Named in the code but not described in lineage_notes.py.')
            nodes.append(by[nid])
        return nid

    code_of = {}                                  # src -> list of curated code nodes
    for n in nodes:
        if n.get('src'):
            code_of.setdefault(n['src'], []).append(n)
            if n['src'] not in fileset and not os.path.exists(os.path.join(ROOT, n['src'])):
                problems.append(dict(kind='gone', text=f"{n['src']} no longer exists", node=n['id']))

    def file_level(src):
        for n in code_of.get(src, []):
            if not n.get('fn') and not n.get('anchor'):
                return n['id']
        partial = bool(code_of.get(src))          # file described function by function: the rest of it gets its own box
        nid = 'c_' + sanitize(src)
        if nid not in by:
            by[nid] = dict(id=nid, t='nb' if src.endswith('.ipynb') else 'script', src=src, path=src, auto=1,
                           label=os.path.basename(src) + (' · other code' if partial else ''), partial=partial,
                           desc=('Code in this file outside the functions described in lineage_notes.py.' if partial
                                 else 'Found in the repository but not described in lineage_notes.py.'))
            nodes.append(by[nid])
        return nid

    detected = {}                                 # (a, b) -> kind
    generic = set()                               # (file node, code node) confirmed by a generic file-name pattern
    imports_of = {}                               # src -> {module file: [(owner, names)]}
    block_text = {}
    for src in files:
        path = os.path.join(ROOT, src)
        is_nb = src.endswith('.ipynb')
        text = notebook_code(path) if is_nb else open(path, errors='replace').read()
        lines = text.split('\n')
        owners = [None] * (len(lines) + 2)        # line -> node id
        curated_here = code_of.get(src, [])
        if not is_nb:
            fns = py_functions(text)
            anchors = []
            for n in curated_here:
                for a in ([n['anchor']] if isinstance(n.get('anchor'), str) else n.get('anchor') or []):
                    m = re.search(a, text, re.M)
                    if m:
                        anchors.append((text.count('\n', 0, m.start()) + 1, n['id']))
                    else:
                        problems.append(dict(kind='gone', text=f"{src}: the block for {n['label']} (anchor {a!r}) was not found", node=n['id']))
            anchors.sort()
            for i, (start, nid) in enumerate(anchors):
                end = anchors[i + 1][0] - 1 if i + 1 < len(anchors) else len(lines)
                for l in range(start, end + 1):
                    owners[l] = nid
                by[nid].setdefault('_lines', []).append(start)
            for n in curated_here:
                for f in ([n['fn']] if isinstance(n.get('fn'), str) else n.get('fn') or []):
                    if f in fns:
                        s, e = fns[f]
                        for l in range(s, e + 1):
                            owners[l] = n['id']
                        by[n['id']].setdefault('_lines', []).append(s)
                    else:
                        problems.append(dict(kind='gone', text=f"{src}: function {f}() for {n['label']} was not found", node=n['id']))
        base_owner = file_level(src)
        own = lambda l: owners[l] if 0 < l < len(owners) and owners[l] else base_owner
        for nid in {o for o in owners if o} | ({base_owner} if base_owner else set()):
            block_text[nid] = block_text.get(nid, '') + '\n'.join(lines[i - 1] for i in range(1, len(lines) + 1) if own(i) == nid)
        try:
            lits = text_literals(text) if is_nb else py_literals(text)
        except SyntaxError:
            lits = text_literals(text)
        for line, lit, w in lits:
            norm = normalize(lit)
            o = own(line)
            if not norm or not o:
                continue
            f = file_node(norm)
            if isinstance(f, set):                # generic name: confirms edges to any of these, adds none
                for x in f:
                    generic.add((x, o))
                continue
            if f == o:
                continue
            key = (o, f) if w else (f, o)
            detected.setdefault(key, 'write' if w else 'read')
        for mod, names in py_imports(text, is_nb):
            mf = module_file(mod, fileset)
            if not mf or mf == src:
                continue
            body = lambda t: re.sub(r'^\s*(import|from)\s.*$', '', t, flags=re.M)
            users = [nid for nid, txt in block_text.items() if by[nid].get('src') == src
                     and any(re.search(r'\b' + re.escape(nm) + r'\b', body(txt)) for nm in names)] or ([base_owner] if base_owner else [])
            imports_of.setdefault(src, {}).setdefault(mf, []).extend(users)
            tgt = file_level(mf)
            if tgt and not by[tgt].get('partial'):     # modules described function by function are linked in the notes
                for u in users:
                    if u and u != tgt:
                        detected.setdefault((tgt, u), 'import')

    # ---- compare
    edges, seen = [], set()
    is_code = lambda nid: by[nid]['t'] in CODE_TYPES and by[nid].get('src')
    for a, b in curated:
        seen.add((a, b))
        note = enotes.get((a, b), '')
        if (a, b) in detected or (b, a) in detected or (a, b) in generic or (b, a) in generic:
            st = 'ok'
        elif is_code(a) and is_code(b) and by[a]['src'] != by[b]['src'] and any(
                b in users for mf, users in imports_of.get(by[b]['src'], {}).items() if mf == by[a]['src']):
            st = 'ok'
        elif (a, b) in indirect:
            st = 'indirect'
        elif (is_code(a) and (by[b].get('match') or is_code(b))) or (is_code(b) and by[a].get('match')):
            st = 'missing'
            if not (by[a].get('legacy') or by[b].get('legacy')):
                problems.append(dict(kind='missing', text=f"{by[a]['label']} → {by[b]['label']} is in the notes but not found in the code", node=b if is_code(b) else a))
        else:
            st = 'manual'
        edges.append(dict(a=a, b=b, st=st, note=note))
    for (a, b), kind in detected.items():
        if (a, b) in seen or (b, a) in seen:
            continue
        edges.append(dict(a=a, b=b, st='auto', note=f'found in the code ({kind})'))
        code = b if kind in ('read', 'import') else a            # the described script that gained a dependency
        other = by[a if code == b else b]
        if any(code == c and re.search(rx, other.get('path', '') + ' ' + other['label']) for c, rx in ignore_new):
            continue
        if kind == 'import' and by[a]['t'] == 'lib':
            continue
        if (not by[code].get('auto') or by[code].get('partial')) and not by[code].get('legacy') and by[code]['t'] != 'lib':
            problems.append(dict(kind='new', text=f"{by[a]['label']} → {by[b]['label']} is in the code but not in the notes ({kind})", node=code))

    # ---- keep auto nodes only when they touch something
    used = {e['a'] for e in edges} | {e['b'] for e in edges}
    nodes = [n for n in nodes if not n.get('auto') or n['id'] in used]
    for n in nodes:
        if n.get('src'):
            ln = min(n.pop('_lines', []) or [0])
            n['path'] = n['src'] + (f':{ln}' if ln else '')
        for k in ('match', 'fn', 'anchor'):
            n.pop(k, None)
        if n.get('flags'):
            n['flags'] = [list(f) for f in n['flags']]
    seen_p, uniq = set(), []
    for p in problems:
        if p['text'] not in seen_p:
            seen_p.add(p['text'])
            uniq.append(p)

    def git(*args):
        try:
            return subprocess.run(['git', *args], cwd=ROOT, capture_output=True, text=True, timeout=10).stdout.strip()
        except Exception:
            return ''
    dirty = [l for l in git('status', '--porcelain', '--', *files, 'experiments/lineage').split('\n') if l.strip()]
    meta = dict(built=datetime.now().strftime('%-d %b %Y, %H:%M:%S'), commit=git('rev-parse', '--short', 'HEAD'), dirty=len(dirty),
                n_files=len(files), n_auto=sum(1 for n in nodes if n.get('auto')))
    data = dict(nodes=nodes, edges=edges, problems=uniq, meta=meta)
    return data


def write(data):
    stable = dict(data, meta={k: v for k, v in data['meta'].items() if k != 'built'})     # reload only when the content changes
    body = json.dumps(stable, ensure_ascii=False, sort_keys=True)
    version = hashlib.sha1((body + open(TEMPLATE).read()).encode()).hexdigest()[:12]
    data['meta']['version'] = version
    html = open(TEMPLATE).read().replace('/*__DATA__*/null', json.dumps(data, ensure_ascii=False).replace('</', '<\\/'))
    tmp = OUT_HTML + '.tmp'
    open(tmp, 'w').write(html)
    os.replace(tmp, OUT_HTML)
    open(OUT_VERSION, 'w').write(version)
    return version


def report(data, verbose=True):
    p = data['problems']
    m = data['meta']
    print(f"lineage: {len(data['nodes'])} boxes, {len(data['edges'])} links, {m['n_files']} files scanned, {len(p)} to check -> {os.path.relpath(OUT_HTML, os.getcwd())}")
    if verbose:
        for x in p:
            print(f"  [{x['kind']}] {x['text']}")


# ------------------------------------------------------------------------------------------------ serve
def signature():
    paths = [os.path.join(ROOT, f) for f in source_files()] + [NOTES, TEMPLATE, os.path.abspath(__file__)]
    sig = []
    for p in paths:
        try:
            sig.append((p, os.stat(p).st_mtime_ns))
        except OSError:
            pass
    return tuple(sig)


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')
        super().end_headers()


def serve(port):
    srv = http.server.ThreadingHTTPServer(('127.0.0.1', port), partial(Quiet, directory=HERE))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    sys.stdout.reconfigure(line_buffering=True)
    print(f'serving http://localhost:{port}/lineage.html  (Ctrl-C to stop; rebuilds when code, notes or template change)')
    last = None
    while True:
        s = signature()
        if s != last:
            last = s
            try:
                data = build()
                write(data)
                print(time.strftime('%H:%M:%S'), end=' ')
                report(data, verbose=False)
            except Exception as e:                  # keep serving the last good page
                print(time.strftime('%H:%M:%S'), 'build failed:', repr(e))
        time.sleep(1.5)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--serve', action='store_true', help='rebuild on change and serve with live reload')
    ap.add_argument('--port', type=int, default=8765)
    ap.add_argument('--check', action='store_true', help='print disagreements between the notes and the code; exit 1 if any')
    ap.add_argument('--quiet', action='store_true')
    a = ap.parse_args()
    if a.serve:
        try:
            serve(a.port)
        except KeyboardInterrupt:
            pass
    else:
        d = build()
        write(d)
        if not a.quiet:
            report(d, verbose=a.check)
        sys.exit(1 if a.check and d['problems'] else 0)
