# Distributed LUCJ (dLUCJ)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25612161.svg)](https://doi.org/10.5281/zenodo.25612161)

Local unitary cluster Jastrow (LUCJ) and circuit-cut, distributed LUCJ (dLUCJ) state preparation on IBM hardware,
with sample-based quantum diagonalization (SQD) post-processing.

Releases of this code are archived on Zenodo. The DOI above, 10.5281/zenodo.25612161, always resolves to the latest release.
The manuscript "Distributed Quantum-Centric Supercomputing for Electronic Structure" used release
[v1.0.0](https://github.com/MSRG/distributed_LUCJ/releases/tag/v1.0.0), archived at
[10.5281/zenodo.25612162](https://doi.org/10.5281/zenodo.25612162).

| Path | Contents |
| --- | --- |
| `dlucj/` | The Python package (`generallucj.py`, `classical.py`, `fulqum_sqd.py`, `ibm_layout_finder.py`) |
| `experiments/` | Hardware-run and post-processing scripts/notebooks, counts and energy files |
| `classical_data/` | Classical reference energies (RHF, HCI, DMRG) |
| `test/` | Tests |

Only the core install (section 1) is needed to build circuits and run on simulators.
IBM credentials (section 2) are needed for hardware, Fulqrum (section 3) for `usefulqrum=True` post-processing,
and Dice (section 4) for HCI/SCI references and the Dice-based SQD solver.

## 1. Install the Python package

Python 3.10 or newer is required (developed on 3.13; the cluster uses 3.11).

```bash
conda create -n distributed_LUCJ python=3.13
conda activate distributed_LUCJ

git clone https://github.com/MSRG/distributed_LUCJ.git
cd distributed_LUCJ
pip install -e .
```

`pip install -e .` installs the `dlucj` package and the dependencies pinned in `pyproject.toml`
(`qiskit==2.2.1`, `ffsim==0.0.60`, `qiskit-addon-sqd`, `qiskit-addon-cutting`, `qiskit-ibm-runtime`, `pyscf`, `jax`, `primme`, ...).
`requirements.txt` is the full pinned environment from the development machine (including Jupyter); use it instead if you want an identical setup:
`pip install -r requirements.txt && pip install -e . --no-deps`.

Fulqrum and the Dice solver (sections 3 and 4) are separate installs; DMRG tools are the optional `dmrg` extra (section 4c).
`dlucj.generallucj` (circuits, hardware runs, SQD) works without any of them.

## 2. IBM Quantum credentials

Hardware scripts read two environment variables. Never put the key or the instance CRN in a tracked file.

| Variable | Used by |
| --- | --- |
| `IBM_QUANTUM_TOKEN` | Your IBM Quantum API key. Required by the `HardwareRuns*` scripts/notebooks and `HardwareRunsLargeShots.py` |
| `IBM_QUANTUM_INSTANCE_EU` | Optional: the EU instance CRN, used for `ibm_aachen` runs by `HardwareRunsLargeShots.py --backends ibm_aachen` |
| `IBM_QUANTUM_INSTANCE` | The instance CRN (`crn:v1:bluemix:...::`). Required by `HardwareRunsLargeShots.py`; optional for the post-processing scripts, which never submit jobs |

Set them once with the helper script, which stores them in `~/.ibm_quantum_env` (mode 600) and sources that file from `~/.zshrc` / `~/.bashrc`:

```bash
./setup_ibm_env.sh              # from the repo root; Enter keeps the stored API key and instances
source ~/.ibm_quantum_env       # load into the current shell
```

To rotate the key later, create a new key on the IBM Quantum Platform, delete the old one (IBM Cloud, Manage, Access (IAM), API keys),
and run `./setup_ibm_env.sh` again: paste the new key, and press Enter at the other prompts to keep the stored values.

Notes:
* Jupyter and IDEs started from the Dock/Finder do not see variables from `~/.zshrc`. Start them from a terminal that has run `source ~/.ibm_quantum_env`.
* Set the variables on the cluster too (run the script there, or export them in the SLURM script).
* Alternatively save an account once with `QiskitRuntimeService.save_account(channel="ibm_quantum_platform", token=..., instance=..., overwrite=True)`.
  It is stored in `~/.qiskit/qiskit-ibm.json` (`chmod 600` it), and any script that passes `token=None` picks it up.

## 3. Fulqrum (SQD post-processing)

[Fulqrum](https://github.com/qiskit-community/fulqrum) provides the fast subspace diagonalization used when post-processing with `usefulqrum=True`
(`dlucj/fulqum_sqd.py`, `experiments/postprocess_fulqrum_cluster.py`). It is a Cython/C++ package that needs a compiler with OpenMP 3+.
Development used Fulqrum 0.4.1.

```bash
git clone --recurse-submodules https://github.com/qiskit-community/fulqrum.git
cd fulqrum
# if you cloned without --recurse-submodules:  git submodule update --init --recursive

# Linux
pip install .

# macOS: get an OpenMP compiler first
brew install llvm
export PATH="/opt/homebrew/opt/llvm/bin:$PATH"
export LDFLAGS="-L/opt/homebrew/opt/llvm/lib"
export CPPFLAGS="-I/opt/homebrew/opt/llvm/include"
CC=clang CXX=clang++ pip install .
```

Add `FQ_BUILD_PARALLEL=8` in front of `pip install .` for a parallel build, or use `pip install -e .` if you want to edit Fulqrum.
Run this in the same environment as section 1. Check it with `python -c "import fulqrum, primme"`.

## 4. Dice (HCI/SCI references and the Dice SQD solver)

Two different pieces of Dice are used.

**a) `qiskit-addon-dice-solver`.** Provides `solve_hci` / `solve_sci_batch`, used by `run_dice_addon` in `dlucj/classical.py` and by
`experiments/postprocess_dice.py`. In `generallucj.py`, non-Fulqrum SQD post-processing uses the Dice addon when `n_jobs > 1` (Dice under `mpirun -np n_jobs`) and PySCF's solver otherwise;
the post-processing scripts set `n_jobs` from `SLURM_NTASKS`.
The addon builds the Dice C++ executable from source. Upstream supports x86_64 Ubuntu 22.04/24.04 only, and there is no macOS support, so
run Dice work on Linux or on the cluster.

```bash
# system dependencies (Ubuntu), plus a Rust toolchain (https://rustup.rs)
sudo apt install build-essential libboost-all-dev libopenmpi-dev openmpi-bin libhdf5-openmpi-dev

git clone https://github.com/Qiskit/qiskit-addon-dice-solver.git
cd qiskit-addon-dice-solver
git checkout stable/X.Y      # use the stable branch matching your qiskit-addon-sqd version
./build.sh                   # builds the Dice executable
pip install -e .
```

Follow the addon's own README for the current branch and dependency list. On the cluster, load the equivalent modules instead of `apt`
(see section 5). Dice runs through `mpirun`, so an MPI installation must be on your `PATH`.

The custom Dice command-line path in `dlucj/classical.py` (`_call_dice`) looks for the executable at `<exec_dir>/bin/Dice`.
Pass `exec_dir` pointing at the directory that contains `bin/Dice`.

**b) PySCF's SHCI-SCF interface (optional).** `dlucj/classical.py` tries to import `pyscf.shciscf` for a direct SHCI reference
(`SHCISCF`). If it is not available the import is skipped with a warning and only that function is unavailable.
Using it needs a separately built Dice executable and PySCF's SHCI settings; see the PySCF documentation for the configuration.

**c) DMRG references (only to regenerate the DMRG numbers).** `dlucj.classical.run_DMRG` uses PySCF's `dmrgscf` interface with `block2main`.
Both are an optional extra (`pyscf-dmrgscf` is installed from GitHub since it is not on PyPI):

```bash
pip install -e ".[dmrg]"      # pyscf-dmrgscf + block2 (provides block2main)
```

No `settings.py` needs to be created: `run_DMRG` imports `dmrgscf` lazily and points it at `block2main` itself,
so the rest of `dlucj.classical` works without this extra.

## 5. Running on the cluster (SLURM)

`experiments/postprocess_fulqrum_cluster.py` writes `*_post_process.py` and `*_run.sh` files and a `rerun_manifest.txt`;
`experiments/submit_reruns.sh` submits them (`--dry` to preview). The job scripts load these modules and then activate a virtualenv:

```bash
module load python/3.11 StdEnv/2023 openmpi symengine rust hdf5 openblas
virtualenv --no-download $SLURM_TMPDIR/env && source $SLURM_TMPDIR/env/bin/activate   # or your own long-lived venv
pip install --no-index --upgrade pip
pip install --find-links=<your wheelhouse> fulqrum      # build a Fulqrum wheel once: pip wheel . --no-deps -w <wheelhouse>
pip install -e /path/to/distributed_LUCJ
```

`build_wheel.sh` is optional (not needed for `pip install -e .`): `WHEELHOUSE=<dir> ./build_wheel.sh` builds the `distributed-lucj` wheel into a wheelhouse and installs from it.
The job template edits (account, time, memory, venv path) are at the top of the `slurm_template_nibi` string in the script.

## 6. Larger-shot hardware runs (pittsburgh and aachen)

`experiments/HardwareRunsLargeShots.py` submits dLUCJ (and LUCJ where an 80k LUCJ run exists) at higher shot counts, following the shot-scaling analysis in
`experiments/HCIAnalysis.ipynb`. It is a dry run unless you pass `--submit`.

```bash
cd experiments
source ~/.ibm_quantum_env                           # IBM_QUANTUM_TOKEN, IBM_QUANTUM_INSTANCE, IBM_QUANTUM_INSTANCE_EU
python check_backend_limits.py                       # backend limits, remaining quantum seconds, measured shots/s

# split dLUCJ jobs over two backends by remaining quantum time, at the largest common shot count that fits (--fit)
python HardwareRunsLargeShots.py --plan h34 --methods dLUCJ --backends ibm_pittsburgh ibm_aachen --fit
python HardwareRunsLargeShots.py --plan h34 --shots 80000 --backends ibm_aachen   # 80k baseline on a new backend
```

* Each dLUCJ job costs 2 x shots x sampling overhead device shots (alpha and beta halves). The dry run prints hardware shots and seconds per job, per-backend budgets, and
  jobs that do not fit; `--submit` refuses jobs that exceed a budget. Budgets come from the accounts (with the token set) or `--budget ibm_pittsburgh=SECONDS ibm_aachen=SECONDS`.
* `ibm_pittsburgh` uses `IBM_QUANTUM_INSTANCE` and `ibm_aachen` uses `IBM_QUANTUM_INSTANCE_EU`. Different backends have different noise, so compare shot counts on the same backend and run an 80k baseline first.
* Post-process new counts with `N_SHOTS=<shots> python postprocess_fulqrum_cluster.py` (it reads pittsburgh, aachen and quebec counts) and `./submit_reruns.sh`.
  Section 4 of `HCIAnalysis.ipynb` then compares shot counts and backends. Existing `ibm_aachen` counts in the repo are 10,000-shot diatomic runs and are not part of this analysis.

## 7. Manuscript data lineage

`experiments/MANUSCRIPT_PIPELINE.md` gives the order in which to regenerate the manuscript tables and figures.
A local dashboard, `experiments/lineage/lineage.html`, links every figure, table and in-text macro to the script function,
CSV/Excel/JSON files and hardware-run files it comes from, in both directions.

```bash
python experiments/lineage/build_lineage.py            # build once, then open experiments/lineage/lineage.html
python experiments/lineage/build_lineage.py --serve    # http://localhost:8765/lineage.html, rebuilt and reloaded on every change
python experiments/lineage/build_lineage.py --check    # list disagreements between the notes and the code (exit 1 if any)
```

The map combines `experiments/lineage/lineage_notes.py` (hand-written: manuscript items, which function makes which file, what is pasted
by hand or hard-coded) with a scan of the scripts and notebooks for file names they read or write and for local imports. The scan keeps line
numbers current, adds dependencies the notes do not mention (dashed links) and flags noted links it can no longer find in the code.
When a figure, table or script changes, edit `lineage_notes.py` until `--check` is clean. `lineage.html` and `version.txt` are generated and not tracked.

`--check` compares the map with the code, not the numbers. `experiments/lineage/verify_numbers.py` checks the values
against a local clone of the Overleaf project (default `~/overleaf_dlucj`):

```bash
python experiments/lineage/verify_numbers.py --pull      # pull the Overleaf clone, then compare (exit 1 on any mismatch)
python experiments/lineage/verify_numbers.py --regen     # first rerun manuscript_numbers.py and resource_scaling_tables.py; fail if their outputs change
python experiments/lineage/verify_numbers.py --regen-all # also rerun circuit_tables.py and sector_diagnostics.py (slow)
```

It checks that every macro in `numbers.tex`/`macros.tex` has the same value in each Overleaf preamble whose document uses it
(and that no placeholder such as `\dnote{pending}` is used), that every data row of each generated `tab_*.tex` appears in
`SI.tex` or `MANUSCRIPT.tex`, and that each hand-typed
number registered in `experiments/lineage/fact_checks.py` matches its source file.
The numbers quoted in the abstract and Results come from `experiments/manuscript_numbers_text.py`
(`manuscript_tables/numbers_text.tex`, plus `tab_h34_samedevice.tex`), next to `manuscript_numbers.py` and `resource_scaling_tables.py`.
`python experiments/lineage/sync_preambles.py` writes all three macro files into a marked block in both Overleaf preambles
(commit and push the clone afterwards), so nothing is pasted by hand. Register every new hand-typed number there,
or better, turn it into a generated macro. `experiments/lineage/claude_stop_hook.py` runs the verifier as a Claude Code Stop hook
whenever these files change and makes the session fix any mismatch before it finishes.

Things the scripts do not record:
* Every generated table in `experiments/manuscript_tables/` is pasted into `MANUSCRIPT.tex` / `SI.tex` by hand, because the journal class forbids `\input`. The macro files go in through `sync_preambles.py`.
* Table S6 (`tab:diatomic_control`): `circuit_tables.py` writes only the body rows (`tab_diatomic_control_rows.tex`); the caption and header are hand-written.
* Main-text Table 1 hard-codes `g = 9,548` (the H50 LUCJ `80000_..._meta.json`) and the 99.3% break-even (from `tab_teleport.tex`).
  Fig. 5 hard-codes 3,121 shots/s, the 74 s H34 QPU time and which chains show single excitations of the HF determinant.
* `manuscript_figures.py fig1` / `fig5` import `resource_scaling_tables`, which rewrites its tables and `macros.tex` as a side effect.
* `h2n_parameters.xlsx`, `nacenes_parameters.xlsx` and `updated_diatomics_parameters.xlsx` are hand-curated.

## Verify

```bash
python -c "import dlucj.generallucj, dlucj.fulqum_sqd, dlucj.classical; print('dlucj OK')"
python -c "import fulqrum, primme; print('fulqrum OK')"
python -c "import qiskit_addon_dice_solver; print('dice addon OK')"      # Linux/cluster only
python -c "import os; print('IBM env set:', all(k in os.environ for k in ('IBM_QUANTUM_TOKEN','IBM_QUANTUM_INSTANCE')))"
```

A hardware launch can be previewed without spending quantum time:
`cd experiments && python HardwareRunsLargeShots.py` (dry run), then `--submit` to run.
