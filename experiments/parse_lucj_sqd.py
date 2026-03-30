"""
Parse LUCJ-SQD output files and extract iteration/subsample data to CSV.

Filename format:  {name}_{basis}_{layer}_real_ibm_quebec_{LUCJ|dLUCJ}_post_process.o{jobid}
Example:          undecacene_STO-3G_L1_real_ibm_quebec_LUCJ_post_process.o6657496

Output columns:
    name, basis, layer, distributed, jobid,
    iteration, subsample, energy, subspace_dimension

Usage:
    python parse_lucj_sqd.py output_file1.o* [output_file2.o* ...]
    python parse_lucj_sqd.py *.o*                  # glob all output files
    python parse_lucj_sqd.py -o results.csv *.o*   # custom output CSV name
"""

import re
import csv
import sys
import argparse
from pathlib import Path

# Matches: {name}_{basis}_{layer}_real_ibm_quebec_{circuit}_post_process.o{jobid}
# - name: everything up to the first segment that looks like a basis set
#   (contains digits or hyphens, e.g. STO-3G, cc-pVDZ, 6-31G)
# - basis: the basis-set segment
# - layer: e.g. L1, L2
# - circuit: LUCJ or dLUCJ (d prefix → distributed=1)
# - jobid: the numeric suffix after .o
FILENAME_RE = re.compile(
    r"^(?P<name>.+?)_"               # molecule name (non-greedy)
    r"(?P<basis>[A-Za-z0-9][\w\-]*)" # basis set (starts alphanum, may contain - or *)
    r"_(?P<layer>L\d+)"              # layer, e.g. L1
    r"_real_ibm_quebec_"
    r"(?P<circuit>d?LUCJ)"           # dLUCJ or LUCJ
    r"_post_process"
    r"\.o(?P<jobid>\d+)$"
)


def parse_filename(filename):
    """Extract metadata from the output filename. Returns a dict or None."""
    m = FILENAME_RE.match(filename)
    if not m:
        return None
    return {
        "name":        m.group("name"),
        "basis":       m.group("basis"),
        "layer":       m.group("layer"),
        "distributed": 1 if m.group("circuit").startswith("d") else 0,
        "jobid":       int(m.group("jobid")),
    }


def parse_file(filepath):
    """Parse a single LUCJ-SQD output file and return list of row dicts."""
    path = Path(filepath)
    text = path.read_text()

    meta = parse_filename(path.name)
    if meta is None:
        print(f"  WARNING: could not parse filename '{path.name}' — "
              f"metadata columns will be empty.", file=sys.stderr)
        meta = {"name": "", "basis": "", "layer": "", "distributed": "", "jobid": ""}

    rows = []

    # Split on "Iteration N" markers
    iter_blocks = re.split(r"Iteration\s+(\d+)", text)
    # layout: [pre-text, iter_num, content, iter_num, content, ...]

    subsample_re = re.compile(
        r"Subsample\s+(\d+)\s*\n"
        r"\s*Energy:\s*([-\d.eE+]+)\s*\n"
        r"\s*Subspace dimension:\s*(\d+)",
        re.MULTILINE,
    )

    i = 1
    while i < len(iter_blocks) - 1:
        iteration = int(iter_blocks[i])
        block = iter_blocks[i + 1]

        for m in subsample_re.finditer(block):
            rows.append({
                **meta,
                "iteration":         iteration,
                "subsample":         int(m.group(1)),
                "energy":            float(m.group(2)),
                "subspace_dimension": int(m.group(3)),
            })

        i += 2

    return rows


def main():
    parser = argparse.ArgumentParser(
        description="Parse LUCJ-SQD output files into a CSV."
    )
    parser.add_argument("files", nargs="+", help="Output file(s) to parse")
    parser.add_argument(
        "-o", "--output",
        default="lucj_sqd_results.csv",
        help="Output CSV filename (default: lucj_sqd_results.csv)",
    )
    args = parser.parse_args()

    all_rows = []
    for filepath in args.files:
        try:
            rows = parse_file(filepath)
            if not rows:
                print(f"  WARNING: no SQD data found in {filepath}", file=sys.stderr)
            else:
                print(f"  Parsed {len(rows)} rows from {Path(filepath).name}")
            all_rows.extend(rows)
        except FileNotFoundError:
            print(f"  ERROR: file not found: {filepath}", file=sys.stderr)
        except Exception as e:
            print(f"  ERROR parsing {filepath}: {e}", file=sys.stderr)

    if not all_rows:
        print("No data extracted. Exiting.", file=sys.stderr)
        sys.exit(1)

    fieldnames = [
        "name", "basis", "layer", "distributed", "jobid",
        "iteration", "subsample", "energy", "subspace_dimension",
    ]

    with open(args.output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(all_rows)

    print(f"\nWrote {len(all_rows)} rows to {args.output}")


if __name__ == "__main__":
    main()
