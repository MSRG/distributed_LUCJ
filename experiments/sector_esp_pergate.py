"""Per-spin-sector ESP with the calibrated error of every individual gate and qubit, instead of the run medians.

lucj_sector_esp.py and circuit_tables.esp use the median CZ, sqrt(X) and readout errors of a run, which hides single bad
couplers. Here ESP = prod(1 - eps_i) uses the error of the coupler or qubit each gate acts on, from the calibration snapshot
in effect when the job ran (manuscript_data/qpu_calibration_snapshots). LUCJ: gates in the backward light cone of the
measurements of the sector. dLUCJ: the saved half-circuit. A coupler with a reported CZ error of 1 makes the product zero, so
those gates are counted (n_cz_err1) and the ESP is given with them left out (esp_gate_excl).
Covers the systems of SI tab:sector_diag (both methods on ibm_pittsburgh, 8e4 evaluations), or the names given as arguments
(the *.qpy files of the largest systems take long to load). Runs without a saved circuit or snapshot are skipped and printed. DATA points at the checkout that holds the *.qpy files.
Writes manuscript_data/sector_esp_pergate.csv and manuscript_tables/tab_esp_pergate.tex (SI tab:esp_pergate).
"""
import os, sys, json, gzip, warnings
from collections import Counter
warnings.filterwarnings('ignore')
import pandas as pd
from qiskit import qpy

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get('DATA', HERE)


def snapshot(backend, date):
    f = f'{HERE}/manuscript_data/qpu_calibration_snapshots/{backend}_{date[:10]}T{date[11:13]}{date[14:16]}.json.gz'
    if not os.path.exists(f):
        return None
    s = json.load(gzip.open(f))
    ro = [{p['name']: p['value'] for p in q}['readout_error'] for q in s['qubits']]
    err = {'cz': {}, 'sx': {}, 'x': {}}
    for g in s['gates']:
        e = [p['value'] for p in g['parameters'] if p['name'] == 'gate_error']
        if e and g['gate'] in err:
            err[g['gate']][frozenset(g['qubits'])] = e[0]
    return ro, err


def cone(circ, clbits):
    """(gate, qubits) in the backward light cone of the measurements into clbits (None: all measurements)."""
    live, out = set(), []
    for ins in reversed(circ.data):
        name, q = ins.operation.name, frozenset(circ.find_bit(x).index for x in ins.qubits)
        if name == 'measure':
            if clbits is None or circ.find_bit(ins.clbits[0]).index in clbits:
                live |= q
                out.append((name, q))
        elif name != 'barrier' and q & live:
            live |= q
            out.append((name, q))
    return out


def evaluate(ops, snap, c):
    ro, err = snap
    p = {'cz': 1.0, '1q': 1.0, 'ro': 1.0}
    med, n1, cz, high = 1.0, 0, 0, Counter()
    for name, q in ops:
        if name == 'cz':
            cz += 1
            e = err['cz'][q]
            med *= 1 - c.e2q_median
            if e >= 0.01:
                high['-'.join(map(str, sorted(q))) + f':{e:.3g}'] += 1
            if e >= 1:
                n1 += 1
            else:
                p['cz'] *= 1 - e
        elif name in ('sx', 'x'):
            p['1q'] *= 1 - err['sx'][q]
            med *= 1 - c.e1q_median
        elif name == 'measure':
            p['ro'] *= 1 - ro[min(q)]
            med *= 1 - c.readout_median
    return dict(cz=cz, n_cz_err1=n1, esp_median=med, esp_gate_excl=p['cz'] * p['1q'] * p['ro'], esp_cz=p['cz'],
                esp_1q=p['1q'], esp_ro=p['ro'], couplers_over_1pct=' '.join(f'{k}x{v}' for k, v in sorted(high.items())))


def num(v):
    if v >= 0.01:
        return f'{v:.2f}' if v >= 0.1 else f'{v:.3f}'
    m, e = f'{v:.1e}'.split('e')
    return f'${m}\\times10^{{{int(e)}}}$'


def table(df):
    """Rows of SI tab:esp_pergate: 8e4 evaluations, ibm_pittsburgh, the systems of tab:sector_diag."""
    df = df[df.file.str.startswith('80000_') & df.file.str.contains('ibm_pittsburgh')]
    out = []
    for name in ('H10', 'H18', 'H34'):
        for basis in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ'):
            for m in ('LUCJ', 'dLUCJ'):
                r = df[df.file == f'80000_{name}_{basis}_L1_real_ibm_pittsburgh_{m}'].set_index('sector')
                a, b = r.loc['alpha'], r.loc['beta']
                out.append(f'H$_{{{name[1:]}}}$ & {basis} & {m} & {a.n_qubits} & {a.cz:,} & {b.cz:,} & {a.n_cz_err1} & '
                           f'{b.n_cz_err1} & {num(a.esp_median)} & {num(b.esp_median)} & {num(a.esp_gate_excl)} & '
                           f'{num(b.esp_gate_excl)} \\\\'.replace(',', '{,}'))
    with open(f'{HERE}/manuscript_tables/tab_esp_pergate.tex', 'w') as f:
        f.write('\n'.join(out) + '\n')


def main():
    cal = pd.read_csv(f'{HERE}/manuscript_data/qpu_calibration.csv').set_index('file')
    rows = []
    for stem, c in cal.iterrows():
        _, name, basis = stem.split('_')[:3]
        if name not in (sys.argv[1:] or ('H10', 'H18', 'H34')):
            continue
        d, snap = f'{DATA}/{name}/{basis}/L1', snapshot(c.backend, str(c.cal_date))
        if snap is None:
            print('skip (no snapshot)', stem)
            continue
        half = stem.endswith('_dLUCJ')
        for sec in ('alpha', 'beta'):
            f = f'{d}/{stem}_{sec}.qpy' if half else f'{d}/{stem}.qpy'
            if not os.path.exists(f):
                print('skip (no circuit)', stem, sec)
                continue
            circ = qpy.load(open(f, 'rb'))[0]
            circ = circ[0] if isinstance(circ, (list, tuple)) else circ
            n = circ.num_clbits // 2
            bits = None if half else set(range(n)) if sec == 'alpha' else set(range(n, 2 * n))
            rows.append(dict(file=stem, sector=sec, n_qubits=len({q for _, s in cone(circ, None) for q in s}),
                             **evaluate(cone(circ, bits), snap, c)))
    df = pd.DataFrame(rows)
    if len(sys.argv) == 1:
        table(df)
    df.to_csv(f'{HERE}/manuscript_data/sector_esp_pergate.csv', index=False, float_format='%.6g')
    print('wrote', len(rows))


if __name__ == '__main__':
    main()
