"""Input and output file names for re-post-processing a saved LUCJ/dLUCJ hardware run.

Every SQD driver (experiments/repostprocess_v2.py, postprocess_fulqrum_cluster.py,
diatomic_solvers_rerun.py) goes through these helpers so that
  * dLUCJ runs read <run>_signed_counts.npz (per-shot QPD sign restored, alpha/beta in the right
    order) and never the legacy <run>_counts.npz, which has neither;
  * the Hamiltonian is read from the FCIDUMP saved with the hardware run instead of being rebuilt;
  * new results get their own tag and never overwrite an existing energy file.

LUCJ runs have no QPD and no alpha/beta split, so their counts.npz is still the right input.
"""
import glob
import os

# Results of the 2026-12-01 fixes (QPD sign, alpha/beta order, seeded Fulqrum, saved FCIDUMP).
RESULT_TAG = "v3"


def counts_file(run_stem, distributed):
    """SQD input for the run whose files start with run_stem (path without the _counts.npz suffix).
    Raises FileNotFoundError for a dLUCJ run without signed counts rather than falling back."""
    path = run_stem + ("_signed_counts.npz" if distributed else "_counts.npz")
    if not os.path.exists(path):
        hint = " (build it with experiments/qpd_signed_recombine.py)" if distributed else ""
        raise FileNotFoundError(f"missing SQD input {path}{hint}")
    return path


def fcidump_file(run_stem):
    """The FCIDUMP saved with this run, else one saved by another run of the same molecule, basis
    and depth in the same folder (same active space and integrals), else None (rebuild)."""
    own = run_stem + "_FCIDUMP"
    if os.path.exists(own):
        return own
    folder, base = os.path.split(run_stem)
    parts = base.split("_")
    if parts[0].isdigit():                      # drop the shot-count prefix
        parts = parts[1:]
    name, basis, layers = parts[0], parts[1], parts[2]
    tail = f"{name}_{basis}_{layers}_*_FCIDUMP"
    others = sorted(set(glob.glob(os.path.join(folder, tail)) + glob.glob(os.path.join(folder, "*_" + tail))))
    return others[0] if others else None


def result_tag(distributed, negative_weights=None):
    """Tag inserted before _energy_ in the result file name. dLUCJ results that use the sampling
    weights also carry the negative-weight mode, e.g. v3_abs. The PySCF/Dice path does not use the
    weights, so its dLUCJ results pass negative_weights=None."""
    if distributed and negative_weights:
        return f"{RESULT_TAG}_{negative_weights}"
    return RESULT_TAG
