"""Compile classical and quantum energies into the Excel sheets read by the Plots*.ipynb notebooks.

Run from experiments/:
    python compile_energies.py            # dry run: report what would change
    python compile_energies.py --write    # write the sheets

Sheets written (same names/columns the notebooks already read):
    ../classical_data/hchains/energies.xlsx      <- */*/Energy.csv + dmrg_Energy.csv (no cc-pVQZ)
    ../classical_data/diatomics/energies.xlsx    <- uhf_energies.xlsx + */*/dmrg_Energy.csv
    ../classical_data/nacenes/energies.xlsx      <- */*/Energy.csv + dmrg_Energy.csv
    best_Hchains.xlsx                            <- H*/*/*/80000*energy*.txt, LUCJ ibm_quebec / dLUCJ ibm_pittsburgh,aachen
    best_nacenes.xlsx                            <- <acene>/*/*/80000*energy*.txt (same backends), best vs HCI
    updated_{pyscf,fulqrum,dice}_postprocessed_diatomics.xlsx, updated_postprocessed_diatomics.xlsx (= PySCF),
    updated_combined_postprocessed_diatomics.xlsx (FindNewRuns.ipynb)

With --v2 the quantum sheets come from the batch-fixed reprocessing (*_v2_energy_*.json, energy = min_energy:
best of K batches, then best over iterations) and are written next to the old ones with a _v2 suffix
(best_Hchains_v2_<SHOTS>.xlsx, best_nacenes_v2_<SHOTS>.xlsx, updated_postprocessed_diatomics_v2.xlsx), plus
random_control_v2.xlsx pairing each RANDOM run with its hardware run. The classical sheets are untouched.
"""
import argparse
import json
import os
import re
from glob import glob

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CLASSICAL = os.path.join(HERE, "..", "classical_data")
H2N_CHAINS = [2, 10, 18, 26, 34, 42, 50]
ACENES = ["undecacene", "dodecacene", "icosacene", "henicosacene"]

# Hardware runs used for H chains and acenes: LUCJ on ibm_quebec (80k campaign) or ibm_pittsburgh
# (1M campaign, where LUCJ moved there entirely); dLUCJ on ibm_pittsburgh/ibm_aachen either way.
# Override with SHOTS=1000000 python compile_energies.py to compile the 1M-shot campaign instead.
SHOTS = os.environ.get("SHOTS", "80000")
BACKENDS = {"LUCJ": {"ibm_quebec", "ibm_pittsburgh"}, "dLUCJ": {"ibm_pittsburgh", "ibm_aachen"}}
# 80k LUCJ is ibm_quebec except these systems, which have no 80k ibm_quebec counts (same rule as manuscript_data.py).
# The 80k ibm_pittsburgh LUCJ reruns of other chains (H34) are a same-device check, not the reported LUCJ run.
LUCJ_PITTSBURGH = {"H2", "H10", "H18", "undecacene"}


def _reported_backend(r):
    if r["Backend"] not in BACKENDS[r["Distributed"]]:
        return False
    if r["Distributed"] == "LUCJ" and SHOTS == "80000":
        return (r["Backend"] == "ibm_pittsburgh") == (r["Name"] in LUCJ_PITTSBURGH)
    return True


# ---------------------------------------------------------------- classical references

def _dmrg(group_dir):
    rows = []
    for i in glob(os.path.join(group_dir, "*/*/dmrg_Energy.csv")):
        df = pd.read_csv(i, index_col=None).rename(columns={"energy": "Energy"})
        # Prefer the FCIDUMP rerun (classical_data/diatomics/dmrg_fcidump_rerun.py) when it matches exact FCI,
        # the same acceptance rule as collect_dmrg_fcidump.py
        rerun = os.path.join(os.path.dirname(i), "dmrg_fcidump_Energy.csv")
        if os.path.exists(rerun):
            r = pd.read_csv(rerun).iloc[0]
            if abs(r["DMRG_fcidump"] - r["FCI"]) < 1e-6:
                df["Energy"] = r["DMRG_fcidump"]
        # FLi cc-pV[TQ]Z: C1 rerun of the wrong-irrep C2v DMRG (dmrg_rerun.py), accepted if it matches CASCI
        rerun = os.path.join(os.path.dirname(i), "dmrg_Energy_rerun.csv")
        if os.path.exists(rerun):
            r = pd.read_csv(rerun).iloc[0]
            if abs(r["DMRG_c1"] - r["CASCI_rerun"]) < 1e-6:
                df["Energy"] = r["DMRG_c1"]
        basisset, molecule = os.path.relpath(os.path.dirname(i), group_dir).split(os.sep)
        df["Method"] = "DMRG"
        df["Basis Set"] = basisset
        df["Name"] = molecule
        df["Subspace_dim"] = np.nan
        rows.append(df)
    return pd.concat(rows)


def classical_from_csv(group):
    group_dir = os.path.join(CLASSICAL, group)
    energy_df = pd.concat([pd.read_csv(i, index_col=None) for i in glob(os.path.join(group_dir, "*/*/Energy.csv"))], axis=0)
    return pd.concat((energy_df, _dmrg(group_dir))).sort_values(by=["Name", "Basis Set", "Method"])


def classical_hchains():
    df = classical_from_csv("hchains")
    return df[df["Basis Set"] != "cc-pVQZ"]


def classical_diatomics():
    group_dir = os.path.join(CLASSICAL, "diatomics")
    energy_df = pd.read_excel(os.path.join(group_dir, "uhf_energies.xlsx"), index_col=0).reset_index(drop=True)
    return pd.concat((energy_df, _dmrg(group_dir))).sort_values(by=["Name", "Basis Set", "Method"])


# ---------------------------------------------------------------- quantum results

def _read_energy_txt(path):
    """name, basis, distributed, layers, [subspace,] energy  ->  tuple."""
    with open(path) as f:
        lines = f.read().splitlines()
    try:
        name, basis, distributed, layers, energy = lines
        subdim = None
    except ValueError:
        name, basis, distributed, layers, subdim, energy = lines
    energy = float(energy.strip("[]' "))
    return name, basis, int(eval(distributed)), int(layers), energy, subdim


def _backend(path):
    m = re.search(r"_real_(ibm_[a-z]+)_", os.path.basename(path))
    return m.group(1) if m else None


def _batch_params(path):
    stem = os.path.basename(path).replace(".txt", "")
    if "energy_" not in stem:
        return 20000, 5, 15
    return tuple(int(re.findall(r"\d+", s)[0]) for s in stem.split("_")[-3:])


def _allowed_run(path):
    stem = os.path.basename(path)
    method = "dLUCJ" if "_dLUCJ_" in stem else "LUCJ"
    return stem.startswith(f"{SHOTS}_") and _backend(path) in BACKENDS[method]


def quantum_hchains(ref):
    rows = []
    for i in glob(f"H*/*/*/{SHOTS}*energy*.txt"):
        if not re.match(r"^H\d+/", i) or not _allowed_run(i):
            continue
        name, basis, dist, layers, energy, subdim = _read_energy_txt(i)
        rows.append((name, basis, dist, layers, energy, *_batch_params(i), subdim, _backend(i)))
    df = pd.DataFrame(rows, columns=["Name", "Basis Set", "Distributed", "Layers", "Energy",
                                     "SamplesPerBatch", "MaxIter", "NumBatches", "Subspace", "Backend"])
    df["2n"] = [int(n.replace("H", "")) for n in df["Name"]]
    df = df.sort_values(by="2n").dropna(subset=["Subspace"]).astype({"Subspace": int})
    df = df[df["2n"].isin(H2N_CHAINS)]
    df["Distributed"] = df["Distributed"].replace({0: "LUCJ", 1: "dLUCJ"})

    dmrg = ref.loc[ref["Method"] == "DMRG", ["Basis Set", "Name", "Energy"]].rename(columns={"Energy": "DMRG_Energy"})
    df = df.merge(dmrg, on=["Basis Set", "Name"], how="left")
    df["Deviation_mEh"] = (df["Energy"] - df["DMRG_Energy"]) * 1000.0
    df["Deviation_mEh_per_atom"] = df["Deviation_mEh"] / df["2n"]
    return df


def quantum_nacenes(ref):
    rows = []
    for mol in ACENES:
        for i in glob(f"{mol}/*/*/{SHOTS}*energy*.txt"):
            if not _allowed_run(i):
                continue
            name, basis, dist, layers, energy, subdim = _read_energy_txt(i)
            rows.append((name, basis, dist, layers, energy, *_batch_params(i), subdim, _backend(i)))
    allruns = pd.DataFrame(rows, columns=["Name", "Basis Set", "Distributed", "Layers", "Energy",
                                          "SamplesPerBatch", "MaxIter", "NumBatches", "Subspace", "Backend"])
    allruns = allruns.astype({"Subspace": float})

    best = []
    for (name, basis, dist, layers), grp in allruns.groupby(["Name", "Basis Set", "Distributed", "Layers"]):
        hci = ref.loc[(ref["Name"] == name) & (ref["Basis Set"] == basis) & (ref["Method"] == "SCI"), "Energy"]
        grp = grp.copy()
        grp["Deviation"] = (grp["Energy"] - hci.iloc[0]) * 1e3 if len(hci) else np.nan
        pick = grp["Deviation"].abs().idxmin() if len(hci) else grp["Energy"].idxmin()
        best.append(grp.loc[[pick]])
    return pd.concat(best, ignore_index=True).sort_values(by=["Name", "Basis Set", "Distributed"]).reset_index(drop=True)


def quantum_diatomics_solver(names, solver):
    rows = []
    for nam in names:
        for i in glob(f"{nam}/*/*/10000*energy_10000spb_10maxiter_15batches_{solver}.txt"):
            if "_v3" in os.path.basename(i):     # 12-01 reruns go to the *_v3 sheets only
                continue
            name, basis, distributed, layers, subspace, energy = np.genfromtxt(i, dtype=str)
            rows.append((name, basis, eval(distributed), int(layers), int(subspace), float(energy.strip("'[]'"))))
    return pd.DataFrame(rows, columns=["Name", "Basis Set", "Distributed", "Layers", "Subspace", "Energy"])


def quantum_diatomics_combined(pyscfdf, dicedf, fulqrumdf):
    keys = ["Name", "Basis Set", "Distributed", "Layers"]
    merged = pd.merge(pyscfdf.rename(columns={"Subspace": "Subspace (PySCF)", "Energy": "Energy (PySCF)"}),
                      dicedf.rename(columns={"Subspace": "Subspace (Dice)", "Energy": "Energy (Dice)"}), on=keys, how="outer")
    final = pd.merge(merged, fulqrumdf.rename(columns={"Subspace": "Subspace (Fulqrum)", "Energy": "Energy (Fulqrum)"}),
                     on=keys, how="outer")
    final["Minimum Energy"] = final[["Energy (PySCF)", "Energy (Dice)", "Energy (Fulqrum)"]].min(axis=1)
    return final


# ---------------------------------------------------------------- v2 (batch-fixed) quantum results

V2_COLUMNS = ["Name", "Basis Set", "Distributed", "Layers", "Energy", "SamplesPerBatch", "MaxIter", "NumBatches",
              "Subspace", "Backend", "Shots", "Random"]


def _read_v2_json(path):
    with open(path) as f:
        d = json.load(f)
    spb, maxiter, nbatch = (int(x) for x in re.search(r"_(\d+)spb_(\d+)maxiter_(\d+)batches\.json$", path).groups())
    # hardware runs record "method"; the RANDOM control records "distributed" and "random_control"
    method = d["method"] if "method" in d else ("dLUCJ" if d["distributed"] else "LUCJ")
    return (d["name"], d["basis"], method, int(d["layers"]), d["min_energy"],
            spb, maxiter, nbatch, int(d["min_subspace_dimension"]), _backend(path), int(d["n_shots"]),
            "_RANDOM_" in os.path.basename(path))


def v2_runs(pattern):
    # skip one-off controls such as marginal_control.py's *_MARGINAL<seed>_v2_energy_*.json
    rows = [_read_v2_json(i) for i in glob(pattern) if "_MARGINAL" not in os.path.basename(i)]
    return pd.DataFrame(rows, columns=V2_COLUMNS).astype({"Random": bool}) if rows else None


def v3_fetcher(mode):
    """Runs for the *_v3 sheets: dLUCJ from the signed-counts reruns (*_dLUCJ_v3_<mode>_energy_*.json,
    2026-12-01 QPD-sign and alpha/beta fixes), LUCJ from the v2 results, which those fixes do not touch.
    The RANDOM controls are synthetic samples without QPD, so they stay v2."""
    def runs(pattern):
        if "_RANDOM_v2_energy_" in pattern:
            return v2_runs(pattern)
        v3 = v2_runs(pattern.replace("_v2_energy_", f"_dLUCJ_v3_{mode}_energy_"))
        parts = [v3, v2_runs(pattern.replace("_v2_energy_", "_LUCJ_v2_energy_"))]
        if os.environ.get("V3_FALLBACK") == "1":
            # 2026-12-08: until every rerun is in, settings without a v3 file keep their pre-fix v2 dLUCJ value
            # (the same rule as manuscript_data.py); the Version column says which.
            old = v2_runs(pattern.replace("_v2_energy_", "_dLUCJ_v2_energy_"))
            if old is not None:
                key = ["Name", "Basis Set", "Layers", "SamplesPerBatch", "MaxIter", "NumBatches", "Backend", "Shots"]
                have = set(map(tuple, v3[key].values)) if v3 is not None else set()
                old = old[[tuple(r) not in have for r in old[key].values]].assign(Version="v2")
                parts.append(old)
        parts = [p for p in parts if p is not None]
        return pd.concat(parts, ignore_index=True) if parts else None
    return runs


def quantum_diatomics_solver_v3(names, solver, mode):
    """dLUCJ rows from the v3 solver reruns (Fulqrum tagged with the weight mode), LUCJ rows as before."""
    tag = f"v3_{mode}" if solver == "fulqrum" else "v3"
    rows = []
    for nam in names:
        paths = [i for i in glob(f"{nam}/*/*/10000*energy_10000spb_10maxiter_15batches_{solver}.txt")
                 if "_v3" not in os.path.basename(i) and "_dLUCJ_" not in os.path.basename(i)]
        paths += glob(f"{nam}/*/*/10000*_dLUCJ_{tag}_energy_10000spb_10maxiter_15batches_{solver}.txt")
        for i in paths:
            name, basis, distributed, layers, subspace, energy = np.genfromtxt(i, dtype=str)
            rows.append((name, basis, eval(distributed), int(layers), int(subspace), float(energy.strip("'[]'"))))
    return pd.DataFrame(rows, columns=["Name", "Basis Set", "Distributed", "Layers", "Subspace", "Energy"])


def _with_dmrg(df, ref):
    dmrg = ref.loc[ref["Method"] == "DMRG", ["Basis Set", "Name", "Energy"]].rename(columns={"Energy": "DMRG_Energy"})
    df = df.merge(dmrg, on=["Basis Set", "Name"], how="left")
    df["Deviation_mEh"] = (df["Energy"] - df["DMRG_Energy"]) * 1000.0
    return df


def quantum_hchains_v2(ref, runs=None):
    runs = runs or v2_runs
    df = runs(f"H*/*/*/{SHOTS}_*_v2_energy_*.json")
    df = df[~df["Random"] & df["Name"].str.fullmatch(r"H\d+")].copy()
    df = df[df.apply(_reported_backend, axis=1)]
    df["2n"] = [int(n.replace("H", "")) for n in df["Name"]]
    df = df[df["2n"].isin(H2N_CHAINS)].sort_values(by=["2n", "Basis Set", "Distributed", "NumBatches"])
    df = _with_dmrg(df, ref)
    df["Deviation_mEh_per_atom"] = df["Deviation_mEh"] / df["2n"]
    return df.reset_index(drop=True)


def quantum_nacenes_v2(ref, runs=None):
    runs = runs or v2_runs
    df = pd.concat([runs(f"{mol}/*/*/{SHOTS}_*_v2_energy_*.json") for mol in ACENES], ignore_index=True)  # concat drops the None
    df = df[~df["Random"]]
    df = df[df.apply(_reported_backend, axis=1)]
    return _with_dmrg(df, ref).sort_values(by=["Name", "Basis Set", "Distributed", "NumBatches"]).reset_index(drop=True)


def quantum_diatomics_v2(names, runs=None):
    runs = runs or v2_runs
    df = pd.concat([runs(f"{nam}/*/*/10000_*_v2_energy_*.json") for nam in names], ignore_index=True)
    df = df[~df["Random"]].copy()
    df["Distributed"] = df["Distributed"] == "dLUCJ"
    return df[["Name", "Basis Set", "Distributed", "Layers", "Subspace", "Energy", "Backend", "NumBatches"]].reset_index(drop=True)


def random_control_v2(refs, runs=None):
    """Each RANDOM run next to the hardware run with the same system, shots, method, backend and K."""
    rnd = pd.concat([v2_runs(f"{g}/*/*/*_RANDOM_v2_energy_*.json") for g in ["H*"] + ACENES], ignore_index=True)
    rnd = rnd[rnd["Random"]].drop(columns="Random")
    hw = pd.concat([(runs or v2_runs)(f"{g}/*/*/*_v2_energy_*.json") for g in ["H*"] + ACENES], ignore_index=True)
    hw = hw[~hw["Random"]].drop(columns="Random")
    keys = ["Name", "Basis Set", "Distributed", "Layers", "SamplesPerBatch", "MaxIter", "NumBatches", "Backend", "Shots"]
    df = rnd.merge(hw, on=keys, how="left", suffixes=("_random", "_hardware"))
    df["Hardware_minus_random_mEh"] = (df["Energy_hardware"] - df["Energy_random"]) * 1000.0
    return _with_dmrg(df.rename(columns={"Energy_random": "Energy"}), refs).rename(
        columns={"Energy": "Energy_random", "Deviation_mEh": "Random_deviation_mEh"}).sort_values(by=keys).reset_index(drop=True)


# ---------------------------------------------------------------- compare / write

def _summarize(path, new, keys):
    if not os.path.exists(path):
        return f"NEW ({len(new)} rows)"
    old = pd.read_excel(path, index_col=0)
    keys = [k for k in keys if k in old.columns and k in new.columns]
    ecol = next(c for c in ["Energy", "Minimum Energy", "Energy_random"] if c in new.columns)
    o = old[keys + [ecol]].astype({k: str for k in keys})
    n = new[keys + [ecol]].astype({k: str for k in keys})
    m = o.merge(n, on=keys, how="outer", suffixes=("_old", "_new"), indicator=True)
    added = m[m["_merge"] == "right_only"]
    removed = m[m["_merge"] == "left_only"]
    both = m[m["_merge"] == "both"]
    changed = both[~np.isclose(both[f"{ecol}_old"], both[f"{ecol}_new"], atol=1e-9, rtol=0, equal_nan=True)]
    msg = f"{len(old)} -> {len(new)} rows; +{len(added)} added, -{len(removed)} removed, {len(changed)} changed"
    detail = []
    for label, d in [("added", added), ("removed", removed), ("changed", changed)]:
        for _, r in d.head(8).iterrows():
            detail.append(f"      {label:8s} " + " ".join(str(r[k]) for k in keys)
                          + f"  {r[f'{ecol}_old']} -> {r[f'{ecol}_new']}")
        if len(d) > 8:
            detail.append(f"      ... {len(d) - 8} more {label}")
    return "\n".join([msg] + detail)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="write the sheets (default: dry run)")
    ap.add_argument("--v2", action="store_true", help="compile the batch-fixed *_v2_energy_*.json results into *_v2 sheets")
    ap.add_argument("--v3", metavar="MODE", choices=["clip", "nearest", "abs"],
                    help="compile the 12-01 signed-counts dLUCJ reruns made with this negative-weight mode into *_v3 sheets")
    args = ap.parse_args()
    os.chdir(HERE)

    ref_h = classical_hchains()
    ref_d = classical_diatomics()
    ref_n = classical_from_csv("nacenes")

    diatomic_names = pd.read_excel("postprocessed_diatomics.xlsx", index_col=0).rename(columns={"name": "Name"})["Name"].drop_duplicates().values
    pyscfdf = quantum_diatomics_solver(diatomic_names, "pyscf")
    fulqrumdf = quantum_diatomics_solver(diatomic_names, "fulqrum")
    dicedf = quantum_diatomics_solver(diatomic_names, "dice")

    ref_keys = ["Name", "Basis Set", "Method"]
    if args.v3:
        runs = v3_fetcher(args.v3)
        refs = pd.concat([ref_h, ref_n])
        solver = {s: quantum_diatomics_solver_v3(diatomic_names, s, args.v3) for s in ("pyscf", "fulqrum", "dice")}
        d_keys = ["Name", "Basis Set", "Distributed", "Layers"]
        sheets = [
            (f"best_Hchains_v3_{SHOTS}.xlsx", quantum_hchains_v2(ref_h, runs), ["Name", "Basis Set", "Distributed", "Layers", "MaxIter", "NumBatches", "Backend"]),
            (f"best_nacenes_v3_{SHOTS}.xlsx", quantum_nacenes_v2(ref_n, runs), ["Name", "Basis Set", "Distributed", "Layers", "MaxIter", "NumBatches", "Backend"]),
            ("updated_postprocessed_diatomics_v3.xlsx", quantum_diatomics_v2(diatomic_names, runs), ["Name", "Basis Set", "Distributed", "Layers", "NumBatches"]),
            ("random_control_v3.xlsx", random_control_v2(refs, runs), ["Name", "Basis Set", "Distributed", "Shots", "NumBatches", "Backend"]),
            ("updated_pyscf_postprocessed_diatomics_v3.xlsx", solver["pyscf"], d_keys),
            ("updated_combined_postprocessed_diatomics_v3.xlsx",
             quantum_diatomics_combined(solver["pyscf"], solver["dice"], solver["fulqrum"]), d_keys),
        ]
        for path, df, keys in sheets:
            print(f"{path}: {_summarize(path, df, keys)}")
            if args.write:
                df.to_excel(path)
        print("written." if args.write else "dry run: nothing written (use --write).")
        return
    if args.v2:
        refs = pd.concat([ref_h, ref_n])
        sheets = [
            (f"best_Hchains_v2_{SHOTS}.xlsx", quantum_hchains_v2(ref_h), ["Name", "Basis Set", "Distributed", "Layers", "MaxIter", "NumBatches", "Backend"]),
            (f"best_nacenes_v2_{SHOTS}.xlsx", quantum_nacenes_v2(ref_n), ["Name", "Basis Set", "Distributed", "Layers", "MaxIter", "NumBatches", "Backend"]),
            ("updated_postprocessed_diatomics_v2.xlsx", quantum_diatomics_v2(diatomic_names), ["Name", "Basis Set", "Distributed", "Layers", "NumBatches"]),
            ("random_control_v2.xlsx", random_control_v2(refs), ["Name", "Basis Set", "Distributed", "Shots", "NumBatches", "Backend"]),
        ]
        for path, df, keys in sheets:
            print(f"{path}: {_summarize(path, df, keys)}")
            if args.write:
                df.to_excel(path)
        print("written." if args.write else "dry run: nothing written (use --write).")
        return
    q_keys = ["Name", "Basis Set", "Distributed", "Layers", "SamplesPerBatch", "MaxIter", "NumBatches", "Subspace", "Backend"]
    d_keys = ["Name", "Basis Set", "Distributed", "Layers"]
    sheets = [
        (os.path.join(CLASSICAL, "hchains/energies.xlsx"), ref_h, ref_keys),
        (os.path.join(CLASSICAL, "diatomics/energies.xlsx"), ref_d, ref_keys),
        (os.path.join(CLASSICAL, "nacenes/energies.xlsx"), ref_n, ref_keys),
        ("best_Hchains.xlsx", quantum_hchains(ref_h), q_keys),
        ("best_nacenes.xlsx", quantum_nacenes(ref_n), ["Name", "Basis Set", "Distributed", "Layers"]),
        ("updated_pyscf_postprocessed_diatomics.xlsx", pyscfdf, d_keys),
        ("updated_postprocessed_diatomics.xlsx", pyscfdf, d_keys),
        ("updated_fulqrum_postprocessed_diatomics.xlsx", fulqrumdf, d_keys),
        ("updated_dice_postprocessed_diatomics.xlsx", dicedf, d_keys),
        ("updated_combined_postprocessed_diatomics.xlsx", quantum_diatomics_combined(pyscfdf, dicedf, fulqrumdf), d_keys),
    ]
    for path, df, keys in sheets:
        print(f"{os.path.relpath(path, HERE)}: {_summarize(path, df, keys)}")
        if args.write:
            df.to_excel(path)
    print("written." if args.write else "dry run: nothing written (use --write).")


if __name__ == "__main__":
    main()
