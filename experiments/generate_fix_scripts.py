#!/usr/bin/env python3
"""
Parse 5_1_26_runs.txt and generate patched SLURM submission scripts
for jobs that failed due to OOM or the OverflowError (v0 bug).

Usage:
    python3 generate_fix_scripts.py 5_1_26_runs.txt

For each failed/OOM job it will:
  - Reconstruct the run script filename from the error file name
  - Copy the original .sh and patch the SBATCH memory directives
  - Write a master resubmit script: resubmit_fixed.sh
"""

import re
import sys
import os

def parse_runs_file(path):
    with open(path) as f:
        content = f.read()

    blocks = content.strip().split("------------------------------\n")
    blocks = [b.strip() for b in blocks if b.strip()]

    entries = []
    for block in blocks:
        lines = block.splitlines()
        proc_line = next((l for l in lines if l.startswith("Processing:")), None)
        if not proc_line:
            continue
        err_file = proc_line.replace("Processing:", "").strip()

        state_line  = next((l for l in lines if "State:" in l), "")
        mem_line    = next((l for l in lines if "Memory Utilized:" in l and "Efficiency" not in l), "")

        # Parse memory in GB
        mem_gb = 0.0
        m = re.search(r"Memory Utilized:\s+([\d.]+)\s*(GB|MB)", mem_line)
        if m:
            mem_gb = float(m.group(1))
            if m.group(2) == "MB":
                mem_gb /= 1024

        if "OUT_OF_MEMORY" in state_line:
            state = "oom"
        elif "COMPLETED (exit code 0)" in state_line:
            state = "completed"
        elif "FAILED" in state_line:
            state = "failed"
        elif "RUNNING" in state_line:
            state = "running"
        elif "CANCELLED" in state_line:
            state = "cancelled"
        else:
            state = "other"

        entries.append({"err_file": err_file, "state": state, "mem_gb": mem_gb})

    return entries


def err_to_run_script(err_file):
    """
    Convert error filename to run script filename.
    e.g. H34_STO-3G_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_5batches_post_process.e12992235
      -> H34_STO-3G_L1_real_ibm_quebec_LUCJ_20000spb_10maxiter_5batches_run.sh
    """
    # Strip the job id suffix (.eNNNNNNN)
    base = re.sub(r"\.e\d+$", "", err_file)
    # Replace _post_process with _run
    run_base = re.sub(r"_post_process$", "_run", base)
    return run_base + ".sh"


def patch_mem_per_cpu(content, new_mem_per_cpu_gb):
    """Replace --mem-per-cpu=XGB with the new value."""
    patched = re.sub(
        r"(#SBATCH\s+--mem-per-cpu=)\S+",
        f"\\g<1>{new_mem_per_cpu_gb}GB",
        content
    )
    return patched


def classify_fix(state, mem_gb):
    """
    Return (fix_type, new_mem_per_cpu_gb, note).
    fix_type: 'resubmit_only' | 'increase_mem' | 'skip'
    """
    if state == "oom":
        # Hit 320 GB wall (64 cores * 5 GB/core). Double memory.
        return ("increase_mem", 10, f"OOM at {mem_gb:.1f} GB — doubling mem-per-cpu to 10GB")
    elif state == "failed":
        if mem_gb >= 270:
            # Nearly OOM and failed — increase memory substantially
            return ("increase_mem", 15, f"FAILED near OOM ({mem_gb:.1f} GB) — increasing mem-per-cpu to 15GB")
        elif mem_gb < 5:
            # Low mem failed — likely the OverflowError (v0 bug), no memory change needed
            return ("resubmit_only", None, f"FAILED at low mem ({mem_gb:.1f} GB) — likely OverflowError bug, resubmit after code fix")
        else:
            # ~98 GB used, failed — OverflowError on H34 20000spb jobs
            return ("resubmit_only", None, f"FAILED at {mem_gb:.1f} GB — likely OverflowError bug, resubmit after code fix")
    else:
        return ("skip", None, "")


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <runs_txt_file>")
        sys.exit(1)

    runs_file = sys.argv[1]
    entries = parse_runs_file(runs_file)

    to_fix = [(e, *classify_fix(e["state"], e["mem_gb"]))
              for e in entries
              if e["state"] in ("oom", "failed")]

    # Remove 'skip' entries
    to_fix = [(e, ft, mem, note) for (e, ft, mem, note) in to_fix if ft != "skip"]

    print(f"Found {len(to_fix)} jobs to fix.\n")

    os.makedirs("fixed_scripts", exist_ok=True)
    resubmit_lines = ["#!/bin/bash", "# Auto-generated resubmit script", ""]

    mem_patched = 0
    resubmit_only = 0
    missing_scripts = []

    for entry, fix_type, new_mem, note in to_fix:
        err_file  = entry["err_file"]
        run_script = err_to_run_script(err_file)
        out_script = os.path.join("fixed_scripts", run_script)

        print(f"{'OOM' if entry['state']=='oom' else 'FAIL':4s}  {entry['mem_gb']:6.1f} GB  {fix_type:20s}  {run_script}")

        if fix_type == "increase_mem":
            if not os.path.exists(run_script):
                missing_scripts.append(run_script)
                resubmit_lines.append(f"# MISSING SCRIPT: {run_script}  ({note})")
                continue

            with open(run_script) as f:
                content = f.read()

            patched = patch_mem_per_cpu(content, new_mem)
            if patched == content:
                print(f"  WARNING: --mem-per-cpu not found in {run_script}, script unchanged")

            with open(out_script, "w") as f:
                if not patched.startswith("#!"):
                    f.write("#!/bin/bash\n") # Ensure shebang is first
                f.write(patched)

            os.chmod(out_script, 0o755)

            resubmit_lines.append(f"# {note}")
            resubmit_lines.append(f"sbatch fixed_scripts/{run_script}")
            resubmit_lines.append("")
            mem_patched += 1

        elif fix_type == "resubmit_only":
            if not os.path.exists(run_script):
                missing_scripts.append(run_script)
                resubmit_lines.append(f"# MISSING SCRIPT: {run_script}  ({note})")
                continue

            # Copy unchanged — just needs code fix + resubmit
            with open(run_script) as f:
                content = f.read()
            with open(out_script, "w") as f:
                if not content.startswith("#!"):
                    f.write("#!/bin/bash\n") # Ensure shebang is first
                f.write(content)
            os.chmod(out_script, 0o755)

            resubmit_lines.append(f"# {note}")
            resubmit_lines.append(f"sbatch fixed_scripts/{run_script}")
            resubmit_lines.append("")
            resubmit_only += 1

    # Write resubmit script
    with open("resubmit_fixed.sh", "w") as f:
        f.write("\n".join(resubmit_lines) + "\n")
    os.chmod("resubmit_fixed.sh", 0o755)

    print(f"\n{'='*60}")
    print(f"Summary:")
    print(f"  Memory patched (OOM/near-OOM): {mem_patched}")
    print(f"  Resubmit only (code fix):      {resubmit_only}")
    if missing_scripts:
        print(f"\n  WARNING: {len(missing_scripts)} run scripts not found in current directory:")
        for s in missing_scripts:
            print(f"    {s}")
        print("  Run this script from the directory containing your .sh files.")
    print(f"\nFixed scripts written to: fixed_scripts/")
    print(f"Master resubmit script:   resubmit_fixed.sh")
    print(f"\nWorkflow:")
    print(f"  1. Apply the v0 bug fix to fulqum_sqd.py")
    print(f"  2. Run:  bash resubmit_fixed.sh")


if __name__ == "__main__":
    main()
