# Manuscript pipeline: repo changes and how to regenerate tables and figures

## Systems
Hydrogen chains H2, H10, H18, H26, H34, H42, H50 (2 + 8k), plus undecacene, dodecacene, icosacene and henicosacene. H14 and H16 were debugging runs and are excluded from every table, figure and the manuscript text.

## Changes made to the repository
Commit `a4d16ec6` (manuscript pipeline):
- `experiments/diatomic_control.py`: exact FCI, solver ceiling and random-bitstring control for the 280 diatomic cases.
- `experiments/manuscript_data.py`: chain and acene tables and the matched-settings comparison.
- `experiments/circuit_tables.py`: SI circuit-metadata and energy tables.
- `experiments/manuscript_numbers.py`: numbers quoted in the text, as LaTeX macros.
- `experiments/manuscript_figures.py`: all figures.
- `experiments/uoft_style.py`: UofT palette and Nature column widths.
- `experiments/resource_scaling_tables.py` (8 lines changed): caches the ansatz gate counts.
- New output folders: `manuscript_data/`, `manuscript_tables/`, `manuscript_figures/`.

Commit `0d4f98fd`:
- `dlucj/classical.py`: `select_cutoff`, `max_iter` and `max_bond_dim` options; lazy DMRG import.
- `experiments/HardwareRunsLargeShots.py` (large-shot launcher), `check_backend_limits.py`, `counts_diagnostics.py`, `postprocess_fulqrum_cluster.py/.ipynb`, `HCIAnalysis.ipynb`, first `resource_scaling_tables.py`.
- `README.md`, `setup_ibm_env.sh`.

Earlier: `87f713e3` (install docs, `dmrg` extra, parametrised `build_wheel.sh`) and `7171d280` (IBM tokens and instance CRNs replaced by environment variables). The history was rewritten from `b41f93a9` onward.

## Valid data used
- LUCJ on `ibm_quebec`: 10^4 and 8x10^4 shots (no shot scaling).
- dLUCJ on `ibm_aachen` (diatomics) and `ibm_pittsburgh` (chains, acenes).
- The `ibm_quebec` dLUCJ runs are not used: shots were divided by 2 instead of by the number of QPD subexperiments.

## Regenerating tables and figures
Run from `experiments/`, in this order. No hardware or IBM credentials are needed.

```
python diatomic_control.py 10        # manuscript_data/diatomics.csv (slow; 10 workers)
python manuscript_data.py            # chains.csv, shot_scaling_matched.csv
python resource_scaling_tables.py    # gate counts, error bracket, runtime and teleportation tables
python circuit_tables.py             # SI tables (needs chains.csv)
python manuscript_numbers.py         # manuscript_tables/numbers.tex (needs both CSVs)
python manuscript_numbers_text.py    # manuscript_tables/numbers_text.tex, tab_h34_samedevice.tex (abstract/Results numbers)
python manuscript_figures.py         # all figures, or e.g. `fig3 ed1`
```

Outputs: tables in `manuscript_tables/`, figures (PDF and PNG) in `manuscript_figures/`, CSVs in `manuscript_data/`.

To update the manuscript: copy the PDFs into `images/final/`, run `python lineage/sync_preambles.py` to write the macros into both Overleaf preambles, paste changed tables into `MANUSCRIPT.tex` / `SI.tex` (the journal class forbids `\input`), check with `python lineage/verify_numbers.py`, then run pdflatex, bibtex, pdflatex, pdflatex on SI first, then MANUSCRIPT (the main file reads SI labels from `SI.aux`).

## Still missing
dLUCJ energies for H18-H50, undecacene and dodecacene need cluster post-processing (`N_SHOTS=80000 python postprocess_fulqrum_cluster.py`, `submit_reruns.sh`); then rerun `manuscript_data.py` and `manuscript_figures.py`.
