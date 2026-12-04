# Outstanding runs and where each copy is (updated 2026-12-04)

Each row is one result. A row is done when its JSON is on the laptop. Once that happens, cancel the other copies of that row, never before ([duplicate-cancel rule]).

**12-01:** the dLUCJ QPD sign and alpha/beta fixes make every dLUCJ SQD energy computed from the old `_counts.npz` obsolete. All dLUCJ results are being recomputed from `_signed_counts.npz` as `*_v3_abs_energy_*` (abs weights, sqd_seed 12345, saved FCIDUMP; scripts in `experiments/v3_jobs/`). LUCJ results are unaffected and keep their v2 files.

## v3 dLUCJ reruns (main text and SI chain/acene tables)

| Result set | Copies |
|---|---|
| H2, H10 8e4 (6 runs) | done on the laptop 12-01, identical to v2 |
| Diatomics, PySCF (280) + Fulqrum closed shells (72) | done on the laptop 12-01 (v3_local_diatomics.py) |
| H18 8e4, all 9 | done on the laptop 12-03/12-04 (Nibi 29261891/93/94/95/1900/01/02/03/04), within 0.01 mEh of v2. Rorqual 28292814–22 cancelled |
| H26, H34 8e4, K10/15/20, 3 bases (18 runs) | Nibi 29261845–29261890 (all 18 running on 12-04) · Rorqual duplicates, pending: the K10 copies (28292823/26/29/33/36/39) keep their limits, and the H26 K15 and H34 K15/K20 copies were resubmitted 12-04 at 7 d (28554147–28554213, see v3_jobs/jobids_fir_resubmit_20261204.txt). Duplicates are not cancelled before the result is on the laptop. |
| H34/H42/H50 1e6, H42/H50 8e4, polyacenes (93 runs) | Fir 7769960–7770054 (submitted 12-01; IDs in v3_jobs/jobids_fir_20261201.txt) · 12-04: 4 TIMEOUT (7769976 H42 8e4 STO K10 at 15 h, 7769985/86 H42 1e6 STO/DZ K10 at 14 h, 7770036 dodecacene 1e6 K10 at 12 h). v3 runs are ~1.4x slower per iteration than v2 plus several hours more setup, so the Fir limits are too short. Resubmitted at 2.5x: 8507503 (38 h), 8507504/05 (36 h), 8507506 (30 h). Later 12-04 (Grier: make sure everything has adequate resources): the other 78 pending Fir v3 jobs were cancelled and resubmitted at 2.5x their limits (cap 7 d), the 5 running ones got 2.5x copies (8514782–86), and the 6 already at 7 d were kept. Old→new IDs in v3_jobs/jobids_fir_resubmit_20261204.txt. |
| H34 1e6 aachen dLUCJ, 20 iterations, K10–30, 3 bases (15 runs, SI Table S12) | Nibi rrg 29265102–29265116 (520–1500G, 7 d) |

## LUCJ, needed for the main text

| Result | Copies |
|---|---|
| H26 cc-pVDZ 8e4 quebec LUCJ, 10 it, K15 | Nibi rrg 29265101 (1100G, resubmitted 12-01; earlier copies Fir 4694618 and Nibi 29120010 were cancelled 12-01) |
| H34 STO-3G 1e6 pittsburgh LUCJ, 10 it, K30 | Rorqual 25451945 TIMEOUT at 7 d (12-03) · Fir 7361104 (192 cores, 740G, pending) · Nibi rrg 29411239 (192 cores, 1000G, 7 d, submitted 12-03 as backup). Nibi 29120011 cancelled 12-01. |
| H34 cc-pVTZ 1e6 pittsburgh LUCJ, 10 it, K30 | Rorqual 25451949 TIMEOUT at 7 d (12-03) · Fir 6363959 (750G, running since 11-29) |

## LUCJ, SI Table S12 (20 iterations)

| Result | Copies |
|---|---|
| H42 cc-pVDZ 1e6 pittsburgh LUCJ K25 | Nibi 29265097 (1200G, resubmitted 12-01; 28693655 cancelled after 5.0 d, peak 0.90 TB) |
| H42 cc-pVDZ 1e6 pittsburgh LUCJ K30 | Nibi 29265098 (1200G; 28331391 cancelled after 5.0 d, peak 0.94 TB) |
| H42 STO-3G 1e6 pittsburgh LUCJ K30 | Nibi 29265099 (1200G; 28693651 cancelled after 5.0 d, peak 0.81 TB) |
| H42 cc-pVTZ 1e6 pittsburgh LUCJ K30 | Nibi 29265100 (1200G; 28693661 cancelled after 4.9 d, peak 0.91 TB) |

## Controls

| Result | Copies |
|---|---|
| H34 STO-3G 8e4 pittsburgh dLUCJ uniform-random control (114,800 strings, v3 settings), K10/15/20 (Arno 11-27 pt 5) | K10 done on the laptop 12-04 (Nibi 29414394, 23.9% of the DMRG correlation energy) · K15/K20 Nibi 29414395 / 29414396 (running) |

## Classical references

| Result | Copies |
|---|---|
| DMRG M=2000, H34 STO-3G / cc-pVDZ / cc-pVTZ | Fir 6364491 (running) · 6364492 and 6364493 COMPLETED 12-03/04 (not yet pulled) |
| HCI: 1e-5 H50 cc-pVDZ, 1e-6 H50 cc-pVDZ, 1e-6 H34 cc-pVTZ, 1e-5 icosacene, 1e-5 and 1e-6 henicosacene | Nibi 26614740/41/42/45/46/47 (6 TB, pending) |

## Cancelled 12-01 (obsolete: old dLUCJ counts)

Rorqual 27903764–67, 25430822/23, 28127024; Nibi 29117311–14, 29120012/14, 29223570/71 (all 20-iteration H34 aachen dLUCJ, pending). Nibi 29117310 (H34 cc-pVDZ aachen dLUCJ K10, 20 it) completed but is obsolete.

## Done since the ledger started

| Result | Copy that finished |
|---|---|
| H34 cc-pVDZ 1e6 aachen dLUCJ K25 (20 it) | Rorqual 25430821, -17.483946 (11-30) — obsolete since 12-01 (old counts) |
| H42 STO-3G 1e6 pittsburgh LUCJ K25 (20 it) | Nibi 28693649, -20.940476 (12-01) |
| H42 cc-pVTZ 1e6 pittsburgh LUCJ K25 (20 it) | Nibi 28693659, -21.600519 (12-01) |

Failed and not resubmitted: HCI 1e-6 H50 STO-3G (Nibi 26614739, OOM at 6 TB).

Memory lessons: the H34 1e6 aachen 20-iteration runs died at 254 to 740G (OOM or bus error). The H26 cc-pVDZ quebec K15 run died at 700G. The H34 1e6 pittsburgh LUCJ K30 cc-pVTZ run died at 520G on Fir. H42 1e6 LUCJ 20-iteration K25/K30 peak at 0.81–0.94 TB. The 1e6 runs take 3 to 7 days.

[duplicate-cancel rule]: never scancel a copy until the result is finished somewhere and pulled to the laptop.
