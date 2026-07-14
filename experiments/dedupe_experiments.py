#!/usr/bin/env python3
"""
dedupe_experiments.py

Removes files sitting in the top-level `experiments/` directory when an
identical copy already exists in their "destination" subdirectory
(molecule/basis/Lx/), which is inferred from the filename itself.

Filename convention (fields split on "_"):
    {jobid}_{molecule}_{basis}_{layer}_real_ibm_quebec_{method}_{suffix...}

    e.g. 80000_dodecacene_STO-3G_L1_real_ibm_quebec_dLUCJ_alpha.qpy
         -> destination dir: dodecacene/STO-3G/L1/

For each top-level file matching this pattern, the script looks in
<molecule>/<basis>/<layer>/ for either:
  - a file with the exact same name, or
  - a file with the same name but the leading "{jobid}_" stripped

If a match is found AND its content is byte-identical (checksum compared),
the top-level file is deleted (or reported, in dry-run mode). If a
same-named file exists but content differs, it is reported as a CONFLICT
and left alone.

Usage:
    python3 dedupe_experiments.py [--root PATH] [--apply] [-v]

    --root PATH   Path to the experiments directory (default: current dir)
    --apply       Actually delete files. Without this flag, it's a dry run.
    -v            Verbose: also print files that were skipped/not matched.
"""

import argparse
import hashlib
import re
import sys
from pathlib import Path

# Matches: {jobid}_{molecule}_{basis}_{layer}_real_ibm_quebec_{rest}
PATTERN = re.compile(
    r"^(?P<jobid>\d+)_"
    r"(?P<molecule>[^_]+)_"
    r"(?P<basis>[^_]+)_"
    r"(?P<layer>L\d+)_"
    r"real_ibm_quebec_"
    r"(?P<rest>.+)$"
)


def md5sum(path: Path, chunk_size: int = 1 << 20) -> str:
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def find_destination_candidates(root: Path, fname: str):
    """Return list of (dest_path) candidates for a given top-level filename."""
    m = PATTERN.match(fname)
    if not m:
        return None, None

    molecule = m.group("molecule")
    basis = m.group("basis")
    layer = m.group("layer")
    jobid = m.group("jobid")

    dest_dir = root / molecule / basis / layer

    candidates = [
        dest_dir / fname,                       # exact same name (with jobid)
        dest_dir / fname[len(jobid) + 1:],       # jobid prefix stripped
    ]
    return dest_dir, candidates


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=".", help="Path to experiments directory (default: cwd)")
    parser.add_argument("--apply", action="store_true", help="Actually delete files (default: dry run)")
    parser.add_argument("-v", "--verbose", action="store_true", help="Print skipped/unmatched files too")
    args = parser.parse_args()

    root = Path(args.root).resolve()
    if not root.is_dir():
        print(f"Error: {root} is not a directory", file=sys.stderr)
        sys.exit(1)

    top_files = [p for p in root.iterdir() if p.is_file()]

    to_delete = []
    conflicts = []
    unmatched = []
    no_dest = []

    for path in sorted(top_files):
        dest_dir, candidates = find_destination_candidates(root, path.name)
        if candidates is None:
            unmatched.append(path)
            continue

        if not dest_dir.is_dir():
            no_dest.append((path, dest_dir))
            continue

        match_found = False
        for cand in candidates:
            if cand.exists() and cand.is_file():
                if md5sum(path) == md5sum(cand):
                    to_delete.append((path, cand))
                    match_found = True
                else:
                    conflicts.append((path, cand))
                    match_found = True
                break

        if not match_found:
            no_dest.append((path, dest_dir))

    print(f"Root: {root}\n")

    print(f"=== {'WILL DELETE' if args.apply else 'WOULD DELETE (dry run)'} ({len(to_delete)}) ===")
    for src, dest in to_delete:
        print(f"  {src.name}  ==  {dest.relative_to(root)}")

    if conflicts:
        print(f"\n=== CONFLICTS - same name, different content, left alone ({len(conflicts)}) ===")
        for src, dest in conflicts:
            print(f"  {src.name}  !=  {dest.relative_to(root)}")

    if args.verbose:
        if no_dest:
            print(f"\n=== NO MATCH FOUND ({len(no_dest)}) ===")
            for src, dest_dir in no_dest:
                print(f"  {src.name}  (expected dir: {dest_dir.relative_to(root)})")
        if unmatched:
            print(f"\n=== FILENAME DID NOT MATCH PATTERN ({len(unmatched)}) ===")
            for src in unmatched:
                print(f"  {src.name}")

    print(f"\nSummary: {len(to_delete)} to delete, {len(conflicts)} conflicts, "
          f"{len(no_dest)} no match, {len(unmatched)} unmatched pattern.")

    if args.apply:
        for src, _ in to_delete:
            src.unlink()
        print(f"\nDeleted {len(to_delete)} files.")
    else:
        print("\nDry run only — no files deleted. Re-run with --apply to actually delete.")


if __name__ == "__main__":
    main()
