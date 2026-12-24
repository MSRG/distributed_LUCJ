# Data for: Distributed Quantum-Centric Supercomputing for Electronic Structure

Grier M. Jones, Aditya K. Rao, Jenny R. Moore, Sean J. Wagner, Ibrahim Shehzad and Hans-Arno Jacobsen.
DOI 10.5281/zenodo.25500539. License CC BY 4.0.

This record holds the hardware samples, circuits, Hamiltonians, SQD energies and classical reference energies behind the article and its Supporting Information.
The code that produced and analyses them is in the distributed_LUCJ repository (https://github.com/MSRG/distributed_LUCJ).
`experiments/MANUSCRIPT_PIPELINE.md` in the repository gives the commands that turn these files into the tables and figures of the article.

## Archives

Each archive unpacks into the same paths as the repository, so unpacking all of them into a checkout of the repository restores the working tree the analysis expects.
`MANIFEST.tsv` lists every file, its size and the archive that holds it.
Archives larger than 2 GiB are stored as 1 GiB parts named `<archive>.part00`, `<archive>.part01` and so on, which are joined with `cat <archive>.part* > <archive>`.
`archive_md5.txt` gives the MD5 checksum of every joined archive.

| Archive | Contents |
| --- | --- |
| `H2.tar` ... `H50.tar` | Hydrogen chains H2, H10, H18, H26, H34, H42 and H50 (`experiments/H<n>/`). |
| `H14.tar`, `H16.tar` | Two debugging chains that are not used in the article, kept for completeness. |
| `undecacene.tar`, `dodecacene.tar`, `icosacene.tar`, `henicosacene.tar` | The four polyacenes. |
| `diatomics.tar` | The 35 diatomic molecules (`experiments/<AB>/`). |
| `classical_data.tar` | CASCI, HCI (Dice) and DMRG (block2) reference calculations: inputs, job scripts, logs and energies. |
| `dlucj_qpd_raw.tar` | Raw per-shot registers of every dLUCJ run (`dLUCJ_qpd_raw/*_qpdraw.npz`), from which the signed counts were rebuilt. |
| `tables_and_calibration.tar` | The compiled tables used in the article (`experiments/manuscript_data/`, `experiments/manuscript_tables/`, the `*.xlsx` result sheets), geometries (`experiments/molecules/`), device calibration snapshots and the duplicate-run record. |

## Layout and file names

Within a system the files are in `experiments/<system>/<basis>/L<layers>/` and are named

    <shots>_<system>_<basis>_L<layers>_real_<backend>_<method>_<suffix>

where `<shots>` is the number of evaluations (10000, 80000 or 1000000), `<backend>` is `ibm_quebec`, `ibm_pittsburgh` or `ibm_aachen`, and `<method>` is `LUCJ` (one monolithic circuit) or `dLUCJ` (the circuit cut between the alpha- and beta-spin orbitals).
Files without the `<shots>_` prefix belong to the first campaign of 10^4 shots on `ibm_quebec`.

| Suffix | Contents |
| --- | --- |
| `.qpy`, `_alpha.qpy`, `_beta.qpy` | Transpiled circuits (Qiskit QPY), one for LUCJ and one per spin sector for dLUCJ. |
| `_FCIDUMP` | Active-space Hamiltonian used for SQD. |
| `_meta.json`, `_job_metadata.json`, `_jobid.txt` | Circuit and run metadata and the IBM Quantum job identifiers. |
| `_counts.npz` | Measured bitstrings and weights. For dLUCJ these are the original recombination without the per-shot QPD sign. |
| `_signed_counts.npz` | dLUCJ counts with the per-shot QPD sign restored (the counts used in the article). |
| `_raw_registers_alpha.npz`, `_raw_registers_beta.npz` | Raw subcircuit registers of a dLUCJ run. |
| `_UNSIGNED_counts.npz`, `_UNIFORM_counts.npz`, `_MARGINAL0_counts.npz` | Controls: dLUCJ without the QPD sign, uniformly random bitstrings, and marginal recombination. |
| `_energy_<spb>spb_<it>maxiter_<K>batches.txt` | First SQD post-processing. Superseded, because it kept only the last batch (see below). |
| `_v2_energy_<spb>spb_<it>maxiter_<K>batches.json` | SQD energies after the batch fix. Used for every LUCJ entry. |
| `_v3_abs_energy_<spb>spb_<it>maxiter_<K>batches.json` | dLUCJ SQD energies from the signed counts, with negative quasi-probabilities weighted by their absolute value. Used for the dLUCJ entries of the chains and polyacenes, except the three 20-iteration H34 entries that the Supporting Information marks as unsigned. |
| `_RANDOM_*`, `_UNIFORM_*`, `_UNSIGNED_*`, `_MARGINAL0_*` energy files | SQD energies of the controls. |
| `_SCI_*.npz`, `_*_pyscf/dice/fulqrum` | Diatomic SQD results per eigensolver (PySCF, Dice and Fulqrum). |

`<spb>` is the number of samples per batch, `<it>` the number of SQD iterations and `<K>` the number of batches.

## Runs kept but not used in the article

- The dLUCJ runs on `ibm_quebec`. These ran each QPD subexperiment with the shots divided by the number of spin-sector circuits instead of the number of subexperiments.
- The `_energy_*.txt` files of the chains and polyacenes, which report the last SQD batch instead of the lowest.
- Every dLUCJ energy computed from `_counts.npz` instead of `_signed_counts.npz`, that is the dLUCJ `_v2_energy_*` files of the chains and polyacenes, except the three 20-iteration H34 entries named above.
- The debugging chains H14 and H16.

The 8x10^4-shot icosacene dLUCJ run has no FCIDUMP of its own. Its SQD runs use the FCIDUMP of the 10^6-shot icosacene run, which describes the same molecule, basis and active space.
