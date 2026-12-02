"""Per-spin-sector estimated success probability of the monolithic LUCJ circuits (Arno, 2026-11-27, point 1b).

SQD pairs every sampled alpha string with every sampled beta string, so what matters for one sector is whether its own
measured string is error-free, not whether a whole shot is. For a monolithic LUCJ circuit, the gates that can corrupt the
alpha string are those in the backward light cone of the alpha measurements (clbits 0..N_MO-1, the ffsim convention: qubit i
of the logical circuit is measured into clbit i, alpha first). We count the CZ, sqrt(X)/X gates and measurements in that
cone on the executed (ISA) circuit and evaluate ESP = prod(1 - eps) with the median error rates of the run
(qpu_calibration.csv), exactly as circuit_tables.esp does for the whole circuit. The beta sector is treated the same way.
For dLUCJ the sector ESP is the ESP of the half-circuit itself (circuit_tables.esp), so nothing is computed here.

The run files (*.qpy, *_meta.json) are not all in git; DATA points at the checkout that holds them.
Writes manuscript_data/lucj_sector_esp.csv (one row per LUCJ hardware run with a calibration entry).
"""
import os, sys, glob, json, warnings
warnings.filterwarnings('ignore')
import pandas as pd
from qiskit import qpy

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get('DATA', HERE)
sys.path.insert(0, HERE)


def esp_counts(g, c):
    """Same as circuit_tables.esp_counts: CZ with the median CZ error, sqrt(X) and X with the median sqrt(X) error,
    measurements with the median readout error; rz is virtual."""
    n1 = g.get('sx', 0) + g.get('x', 0)
    return (1 - c.e2q_median) ** g.get('cz', 0) * (1 - c.e1q_median) ** n1 * (1 - c.readout_median) ** g.get('measure', 0)


def cone_counts(circ, clbits):
    """Gate counts in the backward light cone of the measurements into the given clbit indices."""
    live = set()
    counts = {}
    for ins in reversed(circ.data):
        name = ins.operation.name
        qs = {circ.find_bit(q).index for q in ins.qubits}
        if name == 'measure':
            if circ.find_bit(ins.clbits[0]).index in clbits:
                live |= qs
                counts['measure'] = counts.get('measure', 0) + 1
            continue
        if name == 'barrier' or not (qs & live):
            continue
        live |= qs
        counts[name] = counts.get(name, 0) + 1
    return counts


def main():
    cal = pd.read_csv(f'{HERE}/manuscript_data/qpu_calibration.csv').set_index('file')
    rows = []
    for stem in cal.index:
        if not stem.endswith('_LUCJ'):
            continue
        name, basis = stem.split('_')[1], stem.split('_')[2]
        d = f'{DATA}/{name}/{basis}/L1'
        qf = sorted(glob.glob(f'{d}/{stem}*.qpy'))
        mf = f'{d}/{stem}_meta.json'
        if not qf or not os.path.exists(mf):
            print('skip', stem)
            continue
        circ = qpy.load(open(qf[0], 'rb'))[0]
        meta = json.load(open(mf))
        norb = circ.num_clbits // 2
        c = cal.loc[stem]
        ga = cone_counts(circ, set(range(norb)))
        gb = cone_counts(circ, set(range(norb, 2 * norb)))
        rows.append(dict(file=stem, norb=norb, cz_total=meta['gatecounts'].get('cz', 0),
                         cz_alpha_cone=ga.get('cz', 0), cz_beta_cone=gb.get('cz', 0),
                         esp_total=esp_counts(meta['gatecounts'], c),
                         esp_alpha=esp_counts(ga, c), esp_beta=esp_counts(gb, c),
                         sqrt_esp_total=esp_counts(meta['gatecounts'], c) ** 0.5))
        r = rows[-1]
        print(f"{stem:55s} CZ {r['cz_total']:5d} cone a/b {r['cz_alpha_cone']:5d}/{r['cz_beta_cone']:5d} "
              f"ESP {r['esp_total']:.2e} a {r['esp_alpha']:.2e} b {r['esp_beta']:.2e} sqrt {r['sqrt_esp_total']:.2e}")
    pd.DataFrame(rows).to_csv(f'{HERE}/manuscript_data/lucj_sector_esp.csv', index=False)
    print('wrote', len(rows))


if __name__ == '__main__':
    main()
