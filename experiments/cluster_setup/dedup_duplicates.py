"""Cancel the pending copy of duplicated jobs once the other copy has started.

    python dedup_duplicates.py <pairs.csv> [...] [--apply]

Each pairs CSV has columns name,cluster_a,job_a,cluster_b,job_b (cluster names are ssh aliases with an open
ControlMaster socket). Job states come from sacct on each cluster. For every pair:
  - one copy RUNNING/COMPLETED and the other PENDING -> cancel the pending one
  - both RUNNING -> reported only (cancel by hand: one may be close to done)
  - one copy FAILED/OUT_OF_MEMORY/TIMEOUT/CANCELLED and the other PENDING -> keep the pending one
Without --apply it only prints what it would cancel.
"""
import csv
import subprocess
import sys
from collections import defaultdict

apply = "--apply" in sys.argv
files = [a for a in sys.argv[1:] if a != "--apply"]
pairs = [r for f in files for r in csv.DictReader(open(f))]

ids = defaultdict(set)
for r in pairs:
    ids[r["cluster_a"]].add(r["job_a"])
    ids[r["cluster_b"]].add(r["job_b"])


def ssh(host, cmd):
    return subprocess.run(["ssh", "-x", "-o", "BatchMode=yes", host, cmd], capture_output=True, text=True, timeout=300).stdout


state = {}
for host, js in ids.items():
    out = ssh(host, f"sacct -X -n -P -o JobID,State -j {','.join(sorted(js))}")
    for line in out.splitlines():
        jid, st = line.split("|")[:2]
        state[(host, jid)] = st.split()[0]

started = {"RUNNING", "COMPLETED"}
cancel = defaultdict(list)
for r in pairs:
    a, b = (r["cluster_a"], r["job_a"]), (r["cluster_b"], r["job_b"])
    sa, sb = state.get(a, "?"), state.get(b, "?")
    if sa in started and sb == "PENDING":
        cancel[b[0]].append((b[1], r["name"], f"{a[0]} copy {sa}"))
    elif sb in started and sa == "PENDING":
        cancel[a[0]].append((a[1], r["name"], f"{b[0]} copy {sb}"))
    elif sa == sb == "RUNNING":
        print(f"both running: {r['name']} {a} {b}")

for host, lst in cancel.items():
    for jid, name, why in lst:
        print(f"{'cancel' if apply else 'would cancel'} {host} {jid} {name} ({why})")
    if apply:
        ssh(host, "scancel " + " ".join(j for j, _, _ in lst))
counts = defaultdict(int)
for v in state.values():
    counts[v] += 1
print("states:", dict(counts), "| cancellations:", sum(len(v) for v in cancel.values()))
