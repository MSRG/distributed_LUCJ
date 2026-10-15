"""Submit larger-shot hardware runs, following the shot-scaling analysis in HCIAnalysis.ipynb.

    python HardwareRunsLargeShots.py                                  # dry run of plan 'h34' (H34, 800k and 8M shots)
    python HardwareRunsLargeShots.py --plan max                       # dry run of plan 'max' (H42, H50, acenes at 10M shots)
    python HardwareRunsLargeShots.py --plan h34 --methods dLUCJ --backends ibm_pittsburgh ibm_aachen \\
        --budget ibm_pittsburgh=2097 ibm_aachen=2201 --fit           # largest common shot count that fits both budgets
    python HardwareRunsLargeShots.py --plan h34 --shots 80000 --backends ibm_aachen   # 80k baseline on aachen
    python HardwareRunsLargeShots.py ... --submit                     # really submit (uses quantum time)

Counts land in <name>/<basis>/L1/<shots>_<name>_<basis>_L1_real_<backend>_<method>_counts.npz, so existing 80,000-shot files are
untouched. dLUCJ runs on the --backends (default ibm_pittsburgh); with several backends the jobs are packed onto them by
remaining quantum time (largest job first). LUCJ (ibm_pittsburgh) only runs where an 80k LUCJ counts file exists.

Credentials (environment): IBM_QUANTUM_TOKEN, plus one instance CRN per backend: IBM_QUANTUM_INSTANCE (ibm_pittsburgh; set via
`ibmq na` on the NA account) and IBM_QUANTUM_INSTANCE_EU (ibm_aachen, EU account, always set separately). With a token set, the dry
run reads each instance's remaining quantum seconds and visible backends; otherwise pass --budget BACKEND=SECONDS. --submit
refuses jobs that do not fit the budget (--force-budget ignores budgets). ibm_quebec was retired from the account and is no
longer used anywhere in this script.

Cost model: a dLUCJ job runs an alpha and a beta half, each with shots x the circuit-cutting sampling overhead (from the existing 80k
metadata). Time uses the rate measured on the 80k ibm_pittsburgh dLUCJ runs (median 3,121 shots/s; IBM_SHOTS_PER_SEC overrides;
ibm_aachen is assumed equal until measured). ibm_pittsburgh has max_shots = 100,000 per circuit and a 250 us rep delay (ceiling ~4,000
shots/s). Jobs whose subcircuits exceed max_shots are flagged; whether the runtime splits them automatically is untested.
Different backends have different noise: compare shot counts on the same backend, and run an 80k baseline on any new backend.
"""
import argparse
import glob
import json
import os
from itertools import product
from shutil import move

import pandas as pd

PLANS = {
    # HCIAnalysis section 3: H34 needs ~1e5 to 1e7 shots (10 to 100x the current 80k).
    'h34': dict(systems=['H34'], shots=[800_000, 8_000_000]),
    # IBM Quantum Credits proposal to Sieglinde (2026-10): monolithic LUCJ reference reruns on ibm_pittsburgh at 1e6
    # evaluations, matching the distributed runs so LUCJ-vs-dLUCJ is compared on identical hardware instead of the
    # retired ibm_quebec data. Larger/harder systems only (H2-H26 already near-exact at the old shot count); no
    # henicosacene (monolithic not feasible at 172 qubits). Run with --methods LUCJ.
    'sieglinde-lucj': dict(systems=['H34', 'H42', 'H50', 'undecacene', 'dodecacene', 'icosacene'], shots=[1_000_000]),
    # Systems the analysis expects to stay at RHF even with more shots (H42 needs ~1e7 to 1e10; H50 and acenes far more).
    'max': dict(systems=['H42', 'H50', 'undecacene', 'dodecacene', 'icosacene', 'henicosacene'], shots=[10_000_000]),
}
BACKEND = {'dLUCJ': 'ibm_pittsburgh', 'LUCJ': 'ibm_pittsburgh'}       # default backend per method (ibm_quebec retired)
INSTANCE_ENV = {'ibm_pittsburgh': 'IBM_QUANTUM_INSTANCE', 'ibm_aachen': 'IBM_QUANTUM_INSTANCE_EU'}
SHOTS_PER_SEC = float(os.environ.get('IBM_SHOTS_PER_SEC', 3100))     # measured: median 3,121 on the 80k pittsburgh dLUCJ runs
MAX_SHOTS_PER_CIRCUIT = 100_000                                      # ibm_pittsburgh backend max_shots
CEILING_SHOTS_PER_SEC = 4000                                         # 1 / default rep delay of 250 us
FIT_MARGIN = 0.95                                                    # --fit leaves 5% of each budget unused

ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
ap.add_argument('--plan', choices=PLANS, default='h34')
ap.add_argument('--shots', type=int, nargs='+', help='override the shot counts of the plan')
ap.add_argument('--methods', nargs='+', default=['dLUCJ', 'LUCJ'], choices=BACKEND)
ap.add_argument('--bases', nargs='+', help='only these basis sets, e.g. STO-3G')
ap.add_argument('--backends', nargs='+', default=['ibm_pittsburgh'], choices=['ibm_pittsburgh', 'ibm_aachen'],
                help='backends for dLUCJ; several backends split the jobs by remaining quantum time')
ap.add_argument('--budget', nargs='+', default=[], metavar='BACKEND=SECONDS', help='remaining quantum seconds per backend (default: read from the account)')
ap.add_argument('--fit', action='store_true', help='use the largest common shot count whose dLUCJ jobs fit the budgets')
ap.add_argument('--submit', action='store_true', help='actually submit to IBM hardware')
ap.add_argument('--yes', action='store_true', help='skip the confirmation prompt when submitting')
ap.add_argument('--force-budget', action='store_true', help='ignore budgets when submitting')
args = ap.parse_args()
SYSTEMS = PLANS[args.plan]['systems']
SHOTS = args.shots or PLANS[args.plan]['shots']

_status = {}


def account_status(backend):
    """(remaining quantum seconds, visible backend names) for the instance that serves `backend`, or (None, None)."""
    env = INSTANCE_ENV[backend]
    if env in _status:
        return _status[env]
    out = (None, None)
    if os.environ.get("IBM_QUANTUM_TOKEN") and os.environ.get(env):
        try:
            from qiskit_ibm_runtime import QiskitRuntimeService
            svc = QiskitRuntimeService(channel="ibm_quantum_platform", token=os.environ["IBM_QUANTUM_TOKEN"], instance=os.environ[env])
            out = (svc.usage().get("usage_remaining_seconds"), {b.name for b in svc.backends()})
        except Exception as e:
            print(f"(could not query the {env} instance: {type(e).__name__})")
    _status[env] = out
    return out


def parse_budgets():
    b = {}
    for item in args.budget:
        k, v = item.split('=')
        b[k] = float(v)
    return b


BUDGET_ARGS = parse_budgets()


def remaining(backend):
    return BUDGET_ARGS.get(backend, account_status(backend)[0])


def visible(backend):
    return account_status(backend)[1]


cols = ['structure', 'basis', 'sym', 'spin_sq', 'charge', 'n_froz', 'active_space']
h2n = pd.read_excel("h2n_parameters.xlsx", index_col=0)[cols]
acenes = pd.read_excel("nacenes_parameters.xlsx", index_col=0)[cols]
acenes['structure'] = acenes['structure'].str.removeprefix('./')
params = pd.concat([h2n[h2n['basis'] != 'cc-pVQZ'], acenes[acenes['basis'] == 'STO-3G']])
params = params[[os.path.basename(s).replace(".xyz", "") in SYSTEMS for s in params['structure']]]
if args.bases:
    params = params[params['basis'].isin(args.bases)]


def hardware_shots(name, basis, method, layers, n_shots):
    """(shots per half, halves, shots per circuit) actually run on the device, from the existing 80k dLUCJ metadata.
    Each dLUCJ half (alpha, beta) is its own job with n_shots * overhead shots in total over its subcircuits."""
    if method == 'LUCJ':
        return n_shots, 1, n_shots
    meta = f"{name}/{basis}/L{layers}/80000_{name}_{basis}_L{layers}_real_{BACKEND['dLUCJ']}_dLUCJ_meta.json"
    if not os.path.exists(meta):
        return None
    d = json.load(open(meta))
    per_half = n_shots * d['overhead']
    return per_half, 2, per_half / d['number_of_subcircuits']


def seconds(j):
    return 0.0 if j['hw'] is None else j['hw'][0] * j['hw'][1] / SHOTS_PER_SEC


def stem_of(j, backend):
    return f"{j['n_shots']}_{j['name']}_{j['basis']}_L{j['layers']}_real_{backend}_{j['method']}"


def build_jobs(shots_list, log):
    """Candidate jobs. dLUCJ jobs get their backend later (assign); LUCJ stays on ibm_pittsburgh."""
    jobs = []
    for n_shots, (_, row) in product(shots_list, params.iterrows()):
        structure, basis = str(row['structure']), str(row['basis'])
        name, layers = os.path.basename(structure).replace(".xyz", ""), 1
        out_dir = os.path.join(name, basis, f"L{layers}")
        for method in args.methods:
            j = dict(row=row, structure=structure, basis=basis, name=name, layers=layers, method=method, n_shots=n_shots,
                     out_dir=out_dir, hw=hardware_shots(name, basis, method, layers, n_shots), backend=None)
            if method == 'LUCJ':
                be = BACKEND['LUCJ']
                # Accept an 80k LUCJ baseline on *any* backend as validation that the circuit/pipeline works: the
                # circuit compiles essentially identically across backends (Sieglinde correspondence, 2026-10), so
                # a prior ibm_quebec run is enough to skip straight to the new shot count on ibm_pittsburgh.
                has_baseline = any(
                    os.path.exists(os.path.join(out_dir, f"80000_{name}_{basis}_L{layers}_real_{b}_LUCJ_counts.npz"))
                    for b in (be, 'ibm_quebec')
                )
                if not has_baseline:
                    log(f"SKIP (no existing 80k LUCJ run on any backend): {name} {basis}")
                    continue
                if visible(be) is not None and be not in visible(be):
                    log(f"SKIP ({be} not accessible from this account): {stem_of(j, be)}")
                    continue
                j['backend'] = be
            jobs.append(j)
    return jobs


def assign(jobs, log):
    """Pack the dLUCJ jobs onto --backends, largest first, onto the backend with the most unused budget.
    Returns (jobs to run, jobs that do not fit)."""
    backends = []
    for b in args.backends:
        if visible(b) is not None and b not in visible(b):
            log(f"NOTE: {b} is not accessible from this account, not used")
        else:
            backends.append(b)
    budget = {b: (None if args.force_budget else remaining(b)) for b in backends}
    load = {b: 0.0 for b in backends}

    def free(b):
        return (budget[b] if budget[b] is not None else 1e18) - load[b]

    run, dropped = [j for j in jobs if j['method'] == 'LUCJ'], []
    for j in sorted((j for j in jobs if j['method'] == 'dLUCJ'), key=lambda j: -seconds(j)):
        b = max(backends, key=free) if backends else None
        if b is None or free(b) < seconds(j):
            dropped.append(dict(j, backend=b))
            continue
        load[b] += seconds(j)
        run.append(dict(j, backend=b))
    final = []
    for j in run:
        j['stem'] = stem_of(j, j['backend'])
        existing = (glob.glob(os.path.join(j['out_dir'], f"{j['stem']}_counts.npz"))
                    or glob.glob(f"{j['stem']}_counts.npz"))
        # A dLUCJ job's existence must not be checked only against the backend it was just greedily assigned
        # to -- a run already completed on the *other* backend would otherwise look unsubmitted and get
        # silently resubmitted there (near-miss caught 2026-10-13 with dodecacene/undecacene on ibm_aachen).
        if not existing and j['method'] == 'dLUCJ':
            for b in ('ibm_pittsburgh', 'ibm_aachen'):
                if b == j['backend']:
                    continue
                alt_stem = stem_of(j, b)
                if glob.glob(os.path.join(j['out_dir'], f"{alt_stem}_counts.npz")) or glob.glob(f"{alt_stem}_counts.npz"):
                    existing, j['stem'] = True, alt_stem
                    break
        if existing:
            log(f"SKIP (counts exist): {j['stem']}")
        else:
            final.append(j)
    for j in dropped:
        j['stem'] = stem_of(j, j['backend'] or args.backends[0])
    return final, dropped, load, budget


if args.fit:
    if not any(remaining(b) is not None for b in args.backends):
        raise SystemExit("--fit needs a budget: set IBM_QUANTUM_TOKEN and the instance variables, or pass --budget BACKEND=SECONDS.")
    args.methods = [m for m in args.methods if m == 'dLUCJ']
    quiet = lambda *a: None                                           # noqa: E731

    def feasible(n):
        remaining_ = {b: (remaining(b) or 0) * FIT_MARGIN for b in args.backends}
        saved = dict(BUDGET_ARGS)
        BUDGET_ARGS.update(remaining_)
        try:
            _, dropped, _, _ = assign(build_jobs([n], quiet), quiet)
            return not dropped
        finally:
            BUDGET_ARGS.clear(); BUDGET_ARGS.update(saved)

    lo, hi = 10_000, 200_000_000
    if not feasible(lo):
        raise SystemExit("Even 10,000 shots per job do not fit the budgets.")
    while hi - lo > 10_000:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if feasible(mid) else (lo, mid)
    SHOTS = [lo // 10_000 * 10_000]
    for b in args.backends:                                           # keep the 5% margin in the plan below as well
        BUDGET_ARGS[b] = (remaining(b) or 0) * FIT_MARGIN
    print(f"--fit: largest common shot count that fits {', '.join(args.backends)} with a {int((1 - FIT_MARGIN) * 100)}% margin: {SHOTS[0]:,}\n")

jobs, dropped, load, budget = assign(build_jobs(SHOTS, print), print)

for j in jobs:
    est = "hardware shots unknown (no 80k dLUCJ metadata)"
    if j['hw'] is not None:
        per_half, halves, per_circuit = j['hw']
        hw = per_half * halves
        est = (f"{halves} x {per_half / 1e6:,.1f}M" if halves > 1 else f"{per_half / 1e6:,.1f}M") + \
            f" = ~{hw / 1e6:,.1f}M hardware shots, ~{seconds(j):,.0f} s"
        if per_circuit > MAX_SHOTS_PER_CIRCUIT:
            est += f"; {per_circuit / 1e3:,.0f}k shots/circuit > {MAX_SHOTS_PER_CIRCUIT // 1000}k max_shots"
    print(f"{'SUBMIT' if args.submit else 'WOULD SUBMIT'}: {j['stem']}   [{est}]")
for j in dropped:
    print(f"DOES NOT FIT: {j['stem']}   [needs ~{seconds(j):,.0f} s]")

print(f"\n{len(jobs)} job set(s) to run, {len(dropped)} that do not fit.")
for b in load:
    tot = f"of {budget[b]:,.0f} s remaining ({100 * load[b] / budget[b]:.0f}%)" if budget[b] is not None else "(budget unknown)"
    print(f"  {b}: ~{load[b]:,.0f} s {tot}")
if not any(v is not None for v in budget.values()):
    print("  quantum-time budget unknown: set IBM_QUANTUM_TOKEN + instance variables or pass --budget BACKEND=SECONDS")

if not args.submit or not jobs:
    raise SystemExit(0)
if dropped:
    raise SystemExit("Refusing to submit: some jobs do not fit the budgets. Use --fit, fewer --bases, or fewer --shots (or --force-budget).")
if not args.yes and input("Type SUBMIT to send these to hardware: ").strip() != "SUBMIT":
    raise SystemExit("Aborted.")

from dlucj.generallucj import LUCJ  # noqa: E402  (imported late so dry runs need no credentials)

for j in jobs:
    row, distributed = j['row'], j['method'] == 'dLUCJ'
    os.makedirs(j['out_dir'], exist_ok=True)
    print(f"SUBMITTING: {j['stem']}")
    general_name = LUCJ(
        j['structure'], j['basis'], str(row['sym']),
        n_froz=int(row['n_froz']), active_space=eval(row['active_space']),
        n_electrons=None, n_orbitals=None,
        spin_sq=int(row['spin_sq']), charge=int(row['charge']),
        pattern='alltoall' if distributed else 'heavyhex', layers=j['layers'],
        device='real', shots=j['n_shots'], optimization_level=3,
        token=os.environ["IBM_QUANTUM_TOKEN"], channel='ibm_quantum_platform', instance=os.environ[INSTANCE_ENV[j['backend']]],
        distributed=distributed, backend_name=j['backend'],
        samples_per_batch=20000, max_iterations=10, num_batches=10,
        save_molden=False, verbose=True,
    )(runjobs=True, postprocess=False)
    for f in glob.glob(f"*{general_name}*"):
        try:
            move(f, j['out_dir'])
        except Exception:
            print(f"{f} is in the directory already")
