# Manuscript pipeline: which data, which scripts, in which order

Last checked against the Overleaf project on 2026-12-22 (`verify_numbers.py`: 270 macros, 618 table rows, 17 registered claims, 0 problems).

## Systems
Hydrogen chains H2, H10, H18, H26, H34, H42, H50 (2 + 8k), plus undecacene, dodecacene, icosacene and henicosacene, and the
35 diatomics (280 runs: four basis sets, L = 1 and 3, LUCJ and dLUCJ). H14 and H16 were debugging runs and are excluded from
every table, figure and the manuscript text.

## Which results the manuscript uses
- **LUCJ**: the batch-fixed reprocessing, `*_LUCJ_v2_energy_*.json` (best of the K batches, then best over iterations).
  - 8×10^4 evaluations: `ibm_quebec` for H26, H34, H42, H50 and dodecacene, `ibm_pittsburgh` for H2, H10, H18 and undecacene.
  - The H34 same-device rerun with 8×10^4 evaluations is on `ibm_pittsburgh`.
  - 10^6 evaluations: `ibm_pittsburgh`.
  - Diatomics: `ibm_quebec`, 10^4 shots.
- **dLUCJ**: the reruns from the signed counts, `*_dLUCJ_v3_abs_energy_*.json`.
  - The input is `*_dLUCJ_signed_counts.npz`, with the per-shot QPD sign restored and the absolute values of the weights renormalized.
  - The legacy `*_dLUCJ_counts.npz` (unsigned) and `*_dLUCJ_v2_energy_*.json` are superseded.
  - Exception: three 20-iteration H34 entries (cc-pVDZ n_b = 25, cc-pVTZ n_b = 20 and 25) keep the v2 values, marked ^u in the SI table.
  - Devices: 8×10^4 on `ibm_pittsburgh`. 10^6 on `ibm_aachen` (H34, H42, H50, icosacene) and on `ibm_pittsburgh` (the other polyacenes). Diatomics on `ibm_aachen`.
- **Not used**: the `ibm_quebec` dLUCJ runs. Their shots were divided by 2 instead of by the number of QPD subexperiments.
- **E_ref** is the lowest of CASCI, HCI (lowest over the thresholds run) and DMRG (largest bond dimension run), from `manuscript_data/classical_refs.csv`.
  The extrapolated DMRG energies of undecacene and dodecacene are quoted in Methods but not used as E_ref.
- **Batch statistics** (`manuscript_data/v2_log_stats.csv`) are parsed from the complete job logs.
  - `manuscript_numbers.py` keeps only the runs listed in `manuscript_data/chains_v2.csv` (merged on name, basis, method, backend, shots, version, spb, maxiter, batches; maxiter = 10).
  - Superseded runs and duplicate copies are therefore never counted.
- **Table S8 (diagnostics)** reads the signed counts for the dLUCJ rows (column `counts_file` in `counts_diagnostics.csv`).
  - ℓ_min is the closest valid determinant with nonzero weight (`min_excitation_nz`), because the dLUCJ energies use abs weighting, so negative-weight strings also enter configuration recovery (applied 2026-12-22, Overleaf c460bbb).
  - The positive-weight variant (`min_excitation_pos`) is kept in the CSV. Switching needs a one-line change in `resource_scaling_tables.py`, the SI definition and caption, and the Results sentence on icosacene/henicosacene.

## Data checks before regenerating
- **Job logs.** Copy logs only from finished jobs, and compare each file's size with the cluster copy (`stat -c "%s %n"`), not just its presence.
  - On 2026-12-22, 18 local logs turned out to be truncated copies taken while the jobs were running, and were replaced.
  - Logs go in `v2_jobs/logs/<cluster>/` (v2) and `v3_jobs/logs/<cluster>/` (v3).
- **Counts files.** A counts file pulled from a cluster can differ from the one in the repo.
  - On 2026-12-22 the H50 cc-pVDZ `ibm_quebec` LUCJ counts in the repo did not match IBM job d8otbg0q90bc73e71je0. They were replaced with the Nibi copy, which does match.
  - When in doubt, compare against the IBM job result.
- **Duplicate post-processing runs** differ (no fixed seed before the v3 reruns). The kept copy is the one whose JSON is in the repo.
  - Both copies are recorded in `duplicate_runs/index.csv`.
  - The uniform-control kept-run logs are named in `manuscript_data/uniform_control_dims.csv`.

## Regenerating tables and figures
Run from `experiments/`, in this order. No hardware or IBM credentials are needed.

```
python compile_energies.py --v3 abs --write   # best_Hchains_v3_<SHOTS>.xlsx, best_nacenes_v3_*, updated_*postprocessed_diatomics_v3.xlsx, random_control_v3.xlsx
python diatomic_control.py 10                 # manuscript_data/diatomics.csv (slow; signed counts unless DIATOMIC_V3=0)
python diatomic_solvers.py                    # manuscript_data/diatomic_solvers.csv, si_diatomic_solvers.{csv,tex}
python counts_diagnostics.py                  # counts_diagnostics.csv (dLUCJ rows from the signed counts)
python qpd_negative_weight.py                 # manuscript_data/qpd_negative_weight.csv (all 280 diatomic runs and the chains/polyacenes)
python manuscript_data.py                     # chains.csv, chains_v2.csv, classical_refs.csv, hchains_vs_references.csv
python v2_log_stats.py                        # manuscript_data/v2_log_stats.csv (v2 and v3 job logs)
python resource_scaling_tables.py             # macros.tex, tab_diag.tex, tab_ansatz.tex and the resource tables
python circuit_tables.py                      # SI circuit, energy, reference-gap and control tables (slow: more than 10 minutes)
python manuscript_numbers.py                  # manuscript_tables/numbers.tex
python manuscript_numbers_text.py             # manuscript_tables/numbers_text.tex, tab_h34_samedevice.tex
```

Figures come from the notebooks, executed top to bottom (for example `jupyter nbconvert --to notebook --execute --inplace <nb>`):
- `PlotsDiatomics.ipynb`: Fig. 2 (`dlucjlucjVSclassical_diatomics.png`), `dLUCJ_vs_LUCJ_diatomics.png` and `si_diatomic_solvers.png`. Reads the `*_v3` diatomic sheets.
- `PlotsHchains.ipynb`: Fig. 3 (`dlucjlucjVSclassical_Hchains.png`) and `dLUCJ_vs_LUCJ_H2n.png`. Reads `best_Hchains_v3_80000.xlsx`, `random_control_v3.xlsx` and `classical_refs.csv`.
- `PlotsSamplingOverhead.ipynb`: the four `SamplingOverhead_*.png` SI figures (from the `*_meta.json` files).

They write to `GMJ_Figures/`. Upload the changed PNGs to Overleaf `images/gmj/`.
- `manuscript_figures.py` writes `manuscript_figures/` for `images/final/`, whose includes are commented out in the current manuscript.
- `PlotsPolyacenes.ipynb` still reads the v2 sheets, but none of its figures is included.

Separate, slower analyses whose outputs are pasted as they are:
- `negative_weight_modes.py` (SQD for each negative-weight map; `tab_negative_weight_modes.tex`).
- `sector_diagnostics.py` (`tab_sector_diag.tex`).
- `lucj_sector_esp.py` (`lucj_sector_esp.csv`).
- `sector_esp_pergate.py` (`sector_esp_pergate.csv`, `tab_esp_pergate.tex`: per-sector ESP with the error of each individual gate).
- `noiseless_check/noiseless_signed_check.py` (`results_partA.csv`, `results_partB.csv`).
- `ansatz_gate_counts_tequila.py` (gate and cut counts of the alternative ansätze, `manuscript_data/ansatz_counts_tequila.csv`, read by `resource_scaling_tables.py`). Needs tequila-basic 1.9.9 and qiskit 1.4.2.

## Updating Overleaf
1. Pull the clone (`~/overleaf_dlucj`).
2. Run `python lineage/sync_preambles.py`. It writes `numbers.tex`, `macros.tex` and `numbers_text.tex` into the marked block of both preambles. Never edit that block by hand.
3. Paste the changed generated tables into `SI.tex` / `MANUSCRIPT.tex` (the journal class forbids `\input`).
4. Run `python lineage/verify_numbers.py` (add `--regen` to rerun the fast generators first). It compares:
   - every macro,
   - every row of every generated table (including `tab_diatomic_circuits.tex` since 2026-12-22),
   - the hand-typed numbers registered in `lineage/fact_checks.py`.
5. Build SI first, then MANUSCRIPT (the main file reads SI labels from `SI.aux`), with `latexmk -pdf` on a clean copy of the tracked files.
6. Commit and push the clone.

Register every new hand-typed number in `lineage/fact_checks.py`, or better, turn it into a generated macro.
After changing a script's inputs or outputs, update `lineage/lineage_notes.py` until `python lineage/build_lineage.py --check` is clean.

## History
- Commit `a4d16ec6` introduced the manuscript pipeline (`diatomic_control.py`, `manuscript_data.py`, `circuit_tables.py`, `manuscript_numbers.py`, `manuscript_figures.py`).
- Commit `0d4f98fd` added the classical options, the large-shot launcher, `counts_diagnostics.py` and the first `resource_scaling_tables.py`.
- The history was rewritten from `b41f93a9` onward (`7171d280` replaced the IBM tokens and instance CRNs with environment variables).
- 2026-12-01 to 12-21: the dLUCJ reruns from the signed counts (v3).
- 2026-12-22: tables, figures and macros moved to the v3 results; truncated logs replaced; the H50 cc-pVDZ LUCJ counts file corrected.
