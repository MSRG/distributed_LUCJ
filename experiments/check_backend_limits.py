"""Read-only: backend shot limits, remaining quantum time, and measured time of the existing 80k-shot runs.

    python check_backend_limits.py    # IBM_QUANTUM_TOKEN + IBM_QUANTUM_INSTANCE (US) and, if set, IBM_QUANTUM_INSTANCE_EU (ibm_aachen)
    IBM_ACCOUNT_NAME=ibm_quantum_platform python check_backend_limits.py    # no token: use a saved qiskit account instead
"""
import glob
import json
import os

import numpy as np
from qiskit_ibm_runtime import QiskitRuntimeService

os.chdir(os.path.dirname(os.path.abspath(__file__)))     # run metadata paths are relative to experiments/

WATCH = ("ibm_pittsburgh", "ibm_quebec", "ibm_aachen")


def connect(instance_env):
    if os.environ.get("IBM_QUANTUM_TOKEN"):
        if not os.environ.get(instance_env):
            return None
        return QiskitRuntimeService(channel="ibm_quantum_platform", token=os.environ["IBM_QUANTUM_TOKEN"], instance=os.environ[instance_env])
    return QiskitRuntimeService(name=os.environ.get("IBM_ACCOUNT_NAME", "ibm_quantum_platform")) if instance_env == "IBM_QUANTUM_INSTANCE" else None


svc = svc_eu = None                          # svc: the US instance (existing 80k pittsburgh jobs); svc_eu: the EU instance (aachen)
for label, env in (("US", "IBM_QUANTUM_INSTANCE"), ("EU", "IBM_QUANTUM_INSTANCE_EU")):
    s = connect(env)
    print(f"\n===== {label} instance ({env})")
    if s is None:
        print("not configured")
        continue
    if label == "US":
        svc = s
    else:
        svc_eu = s
    visible = {b.name for b in s.backends()}
    print("backends visible:", ", ".join(sorted(visible)))
    for name in WATCH:
        if name not in visible:
            continue
        be = s.backend(name)
        c = be.configuration()
        print(f"{name}: qubits={be.num_qubits} max_shots={c.max_shots} max_circuits={getattr(c, 'max_experiments', None)} "
              f"rep_delay_range={getattr(c, 'rep_delay_range', None)} default_rep_delay={getattr(c, 'default_rep_delay', None)} "
              f"status={be.status().status_msg}")
    try:
        u = dict(s.usage())
        u.pop("instance_id", None)
        print(f"remaining quantum time: {u.get('usage_remaining_seconds')} s of {u.get('usage_limit_seconds')} s"
              f" (consumed {u.get('usage_consumed_seconds')} s, period {u.get('usage_period', {}).get('end_time')})")
    except Exception as e:
        print(f"usage(): {type(e).__name__}: {str(e)[:120]}")

if svc is None and svc_eu is None:
    raise SystemExit("No instance configured.")


def calibrate(service, label, jobfiles):
    """Measured shots/s: usage() seconds against the device shots recorded in the run metadata."""
    print(f"\n== measured quantum time, {label} (usage seconds / device shots)")
    rates = []
    for jf in jobfiles:
        stem = jf[:-len("_jobid.txt")]
        jid = np.genfromtxt(jf, dtype=str).flatten()[0]
        meta = json.load(open(stem + "_meta.json"))
        shots = 2 * meta["number_of_subcircuits"] * meta["shots_per_subcircuit"]
        try:
            jobs = service.jobs(session_id=jid, limit=50)
            secs = sum(j.usage() for j in jobs)
        except Exception as e:
            print(f"{os.path.basename(stem)[:58]:58s} {type(e).__name__}: {str(e)[:70]}")
            continue
        if not secs:
            print(f"{os.path.basename(stem)[:58]:58s} no jobs/usage visible to this instance")
            continue
        rates.append(shots / secs)
        print(f"{os.path.basename(stem)[:58]:58s} {len(jobs)} jobs {secs:7.1f} s {shots / 1e6:6.2f}M shots -> {shots / secs:6.0f} shots/s "
              f"({meta.get('n_qubits')} qubits, {meta.get('two_qubit_count')} 2q gates)")
    if rates:
        print(f"median measured rate: {np.median(rates):.0f} shots/s (range {min(rates):.0f} to {max(rates):.0f})")


def largest(pattern, n):
    """The n existing runs with the most two-qubit gates (the most relevant for large circuits)."""
    files = [f for f in glob.glob(pattern) if os.path.exists(f[:-len("_jobid.txt")] + "_meta.json")]
    size = lambda f: json.load(open(f[:-len("_jobid.txt")] + "_meta.json")).get("two_qubit_count", 0)  # noqa: E731
    return sorted(files, key=size, reverse=True)[:n]


calibrate(svc, "US instance, ibm_pittsburgh dLUCJ 80k H-chains",
          sorted(glob.glob("H34/*/L1/80000_*pittsburgh_dLUCJ_jobid.txt") + glob.glob("H42/STO-3G/L1/80000_*pittsburgh_dLUCJ_jobid.txt")))
if svc_eu is not None:
    calibrate(svc_eu, "EU instance, ibm_aachen dLUCJ (largest existing diatomic runs, 10k shots; ~20x fewer 2q gates than H34, so an UPPER bound)",
              largest("*/*/L1/*_real_ibm_aachen_dLUCJ_jobid.txt", 6))
else:
    print("\n(EU instance not configured: set IBM_QUANTUM_INSTANCE_EU to measure ibm_aachen from the existing runs)")
