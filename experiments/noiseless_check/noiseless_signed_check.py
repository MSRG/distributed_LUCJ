"""Noiseless check (Arno 12-07 pt 3): the signed QPD recombination of the dLUCJ alpha/beta
subexperiments reproduces the uncut (monolithic) LUCJ distribution; the unsigned one (pre-12-01
code) reproduces the circuit with the cut gates deleted.

Circuits are built exactly as the hardware runs (HardwareRunsLargeShots.py): H_n chains, 0.74 A
spacing, STO-3G, full space, pattern='alltoall' for dLUCJ, layers=1, via dlucj.generallucj.LUCJ.

Part A (exact sub-distributions): every subexperiment is simulated exactly; mid-circuit QPD
measurements are deferred to ancilla qubits (CX), so the joint distribution of
(observable bits, qpd bits) is exact. Recombination weight per joined string
  c_i * (-1)^(parity(qpd_alpha)+parity(qpd_beta)),   string = beta|alpha (alpha low bits),
i.e. the rule in recombine_qpd_subexperiments. num_samples=inf (all QPD terms, exact) where the
term count allows (H2-H6); otherwise a num_samples sweep shows the QPD-sampling error vanishing.

Part B (shots through the production function): AerSimulator noiseless SamplerV2 runs the
subexperiments with the hardware QPD setting (num_samples=1000) and shot scaling, and
dlucj.generallucj.recombine_qpd_subexperiments recombines them. Compared with sampling the
monolithic circuit at the same total shots (the shot-noise floor).

Usage: python noiseless_signed_check.py [max_n]      outputs: results_partA.csv, results_partB.csv
"""
import csv, os, sys, time
import numpy as np
sys.path.insert(0, os.path.expanduser('~/distributed_LUCJ'))
import dlucj.generallucj as gl
from dlucj.generallucj import LUCJ, recombine_qpd_subexperiments
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from qiskit_addon_cutting.qpd import TwoQubitQPDGate

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, 'work'); os.makedirs(WORK, exist_ok=True)
MAX_N = int(sys.argv[1]) if len(sys.argv) > 1 else 10

# capture find_cuts output so the cut-deleted circuit can be built from the same cut circuit
_captured = {}
_orig_find_cuts = gl.find_cuts
def _find_cuts(*a, **k):
    cc, md = _orig_find_cuts(*a, **k)
    _captured['uncut'] = a[0].copy(); _captured['cut_circuit'] = cc.copy(); return cc, md
gl.find_cuts = _find_cuts


def xyz(n):
    p = os.path.join(WORK, f'H{n}.xyz')
    with open(p, 'w') as f:
        f.write(f"{n}\n\n" + "".join(f"H 0.000000 0.000000 {0.74*i:.6f}\n" for i in range(n)))
    return p


def build(n, num_samples):
    cwd = os.getcwd(); os.chdir(WORK)
    try:
        m = LUCJ(xyz(n), 'sto-3g', 'C1', distributed=True, device='statevector', pattern='alltoall')
        m.fcidump_file = None; m.runjobs = True; m.bitarraypath = None
        m.Initialize(); m.qpd_num_samples = num_samples
        sub = m.Circuit()
    finally:
        os.chdir(cwd)
    return m, sub, (_captured['uncut'], _captured['cut_circuit'])


def probs_le(circ):
    """Probabilities of a measurement-free circuit, index = little-endian over qubits."""
    return Statevector(circ).probabilities()


def mono_and_deleted(circs):
    """Uncut circuit (the find_cuts input) and the cut circuit with every QPD gate deleted."""
    uncut, cut_circuit = circs
    mono = QuantumCircuit(uncut.num_qubits)
    for ins in uncut.data:
        if ins.operation.name in ('measure', 'barrier'): continue
        mono.append(ins.operation, [uncut.find_bit(q).index for q in ins.qubits])
    dele = QuantumCircuit(cut_circuit.num_qubits)
    n_del = 0
    for ins in cut_circuit.data:
        op = ins.operation
        if isinstance(op, TwoQubitQPDGate) or op.name.startswith('qpd'):
            n_del += 1; continue
        if op.name in ('measure', 'barrier'): continue
        dele.append(op, [cut_circuit.find_bit(q).index for q in ins.qubits])
    if n_del == 0: raise RuntimeError('no QPD gates found in cut circuit')
    return probs_le(mono), probs_le(dele)


def sub_distribution(circ):
    """Exact joint distribution of (obs value, qpd parity) for one subexperiment.
    Returns dict obs_int -> signed weight sum_{qpd} P(obs,qpd)(-1)^parity(qpd), and unsigned P(obs)."""
    obs_reg = next(r for r in circ.cregs if r.name == gl.OBS_REGISTER)
    nq = circ.num_qubits
    meas = [(ins, circ.find_bit(ins.qubits[0]).index, circ.find_bit(ins.clbits[0])) for ins in circ.data
            if ins.operation.name == 'measure']
    n_anc = len(meas)
    qc = QuantumCircuit(nq + n_anc)
    anc_of = []          # (ancilla index, register name, bit index in register)
    k = 0
    for ins in circ.data:
        name = ins.operation.name
        if name == 'barrier':
            continue
        if getattr(ins.operation, 'condition', None) is not None or name in ('if_else', 'reset', 'while_loop', 'for_loop', 'switch_case'):
            raise RuntimeError(f'unsupported op {name}')
        qs = [circ.find_bit(q).index for q in ins.qubits]
        if name == 'measure':
            cb = circ.find_bit(ins.clbits[0]); reg, idx = cb.registers[0]
            qc.cx(qs[0], nq + k); anc_of.append((nq + k, reg.name, idx)); k += 1
        else:
            qc.append(ins.operation, qs)
    p = probs_le(qc)
    nz = np.nonzero(p > 1e-15)[0]
    signed, unsigned = {}, {}
    for i in nz:
        obs = 0; par = 0
        for a, rname, idx in anc_of:
            b = (i >> a) & 1
            if rname == gl.OBS_REGISTER: obs |= b << idx
            else: par ^= b
        sg = 1 - 2 * par
        signed[obs] = signed.get(obs, 0.0) + sg * p[i]
        unsigned[obs] = unsigned.get(obs, 0.0) + p[i]
    return signed, unsigned, obs_reg.size


def recombine_exact(m, sub):
    n = m.num_orbitals
    tot_s = np.zeros(4 ** n); tot_u = np.zeros(4 ** n)
    cache = {}
    for i, c in enumerate(m.coefficients):
        A = sub_distribution(sub[0][i]); B = sub_distribution(sub[1][i])
        for which, tot in ((0, tot_s), (1, tot_u)):
            a, b = A[which], B[which]
            ka = np.fromiter(a.keys(), int); va = np.fromiter(a.values(), float)
            kb = np.fromiter(b.keys(), int); vb = np.fromiter(b.values(), float)
            idx = (ka[:, None] + (kb[None, :] << n)).ravel()      # beta|alpha, alpha low bits
            np.add.at(tot, idx, c * (va[:, None] * vb[None, :]).ravel())
    return tot_s / tot_s.sum(), tot_u / tot_u.sum()


def tv(p, q):
    return 0.5 * float(np.abs(p - q).sum())


def part_a(ns_list_small, ns_list_large):
    rows = []
    for n in range(2, MAX_N + 1, 2):
        for ns in (ns_list_small if n <= 6 else ns_list_large):
            t = time.time()
            m, sub, cc = build(n, ns)
            mono, dele = mono_and_deleted(cc)
            ps, pu = recombine_exact(m, sub)
            r = dict(n=n, qubits=2 * n, cuts=len(m.cuts), gamma=round(m.overhead, 6), num_samples=ns,
                     n_subexp=len(m.coefficients),
                     tv_signed_vs_uncut=tv(ps, mono), tv_unsigned_vs_uncut=tv(pu, mono),
                     tv_unsigned_vs_deleted=tv(pu, dele), tv_uncut_vs_deleted=tv(mono, dele),
                     neg_mass_signed=float(-ps[ps < 0].sum()), seconds=round(time.time() - t, 1))
            print('A', r, flush=True); rows.append(r)
    return rows


def part_b(n_list, total_shots_list, seed=7):
    from qiskit_aer.primitives import SamplerV2
    rng = np.random.default_rng(seed)
    rows = []
    for n in n_list:
        m, sub, cc = build(n, 1000)
        mono, _ = mono_and_deleted(cc)
        for total in total_shots_list:
            shots = int(total * m.overhead / len(m.coefficients))   # same scaling as the hardware runs
            sampler = SamplerV2(seed=seed)
            from qiskit import transpile
            from qiskit_aer import AerSimulator
            sim = AerSimulator()
            ca = transpile(list(sub[0]), sim, optimization_level=0)
            cb = transpile(list(sub[1]), sim, optimization_level=0)
            ra = sampler.run(ca, shots=shots).result()
            rb = sampler.run(cb, shots=shots).result()
            bm, w = recombine_qpd_subexperiments(ra, rb, m.coefficients, signed=True)
            bmu, wu = recombine_qpd_subexperiments(ra, rb, m.coefficients, signed=False)
            def dense(bm, w):
                # bitstring_matrix rows: leftmost char first = highest bit
                nb = bm.shape[1]; idx = bm.astype(np.int64) @ (1 << np.arange(nb - 1, -1, -1))
                d = np.zeros(4 ** n); np.add.at(d, idx, w); return d
            ps, pu = dense(bm, w), dense(bmu, wu)
            ref = np.bincount(rng.choice(len(mono), size=shots * len(m.coefficients), p=mono / mono.sum()),
                              minlength=len(mono)) / (shots * len(m.coefficients))
            r = dict(n=n, num_samples=1000, n_subexp=len(m.coefficients), shots_per_subexp=shots,
                     total_shots=shots * len(m.coefficients),
                     tv_signed_vs_uncut=tv(ps, mono), tv_unsigned_vs_uncut=tv(pu, mono),
                     tv_uncut_sampled_same_shots=tv(ref, mono))
            print('B', r, flush=True); rows.append(r)
    return rows


def write(rows, name):
    if not rows: return
    with open(os.path.join(HERE, name), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)


if __name__ == '__main__':
    part = os.environ.get('PART', 'AB')
    if 'A' in part:
        write(part_a([np.inf, 1000], [1000, 10_000, 100_000, 1_000_000]), 'results_partA.csv')
    if 'B' in part:
        write(part_b([n for n in (2, 4, 6, 8, 10) if n <= MAX_N], [80_000, 1_000_000, 10_000_000]), 'results_partB.csv')
