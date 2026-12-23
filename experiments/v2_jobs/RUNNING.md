# Outstanding runs and where each copy is (updated 2026-12-21)

Each row is one result. A row is done when its JSON is on the laptop. Once that happens, cancel the other copies of that row, never before ([duplicate-cancel rule]).

**12-21 status:** undecacene 1e6 K10 done (Nibi 30364450 and Fir 8514917 both COMPLETED, identical, -1735.641746), so every v3 dLUCJ row in v3_jobs/manifest.csv is on the laptop. H34 STO 1e6 LUCJ K30 done (Fir 7361104, -17.194340; sacct FAILED only from the localscratch rm), Nibi 29411239 duplicate cancelled. H42 DZ 1e6 LUCJ 20-it K30 done 12-22 (Nibi 30364449 COMPLETED at 6 d 21 h, -21.483968). Still running: HCI 1e-5 icosacene (26614745, 3 d 7 h of 5 d on 12-22). Pending: HCI 1e-5/1e-6 henicosacene (26614746/47). HCI H34 TZ 1e-6 (26614742): Dice converged (131.8 M dets, 10 iterations) and wrote its energy, then the qiskit-addon-dice-solver reader crashed building a dense 1023370 x 1023370 CI vector (7.6 TiB). Energy recovered from shci.e plus E_nuc: -17.602679 (classical_data/hchains/cc-pVTZ/H34/Energy_hci_1e-06.csv, provenance in hci_1e-06_recovered/). Not resubmitted: a rerun would crash the same way. Nothing left on Fir, Rorqual or Narval.

**12-14 status:** pulled 48 results from Nibi and 4 from Fir (H50 STO/DZ 1e6 K15, henicosacene 8e4 K15 and 1e6 K10, Fir 8514858/60/78/81). Every v3 dLUCJ row in v3_jobs/manifest.csv is now on the laptop except **undecacene 1e6 K10** (Nibi 30119456 TIMEOUT at 14 h -> resubmitted 30364450 at 2 d; Fir 8514917 pending) (Fir 8514917 still queued). H34 DZ 8e4 K20 done on the laptop 12-14 evening (Nibi 29783737, -17.501948). Rorqual 28554157 (H34 STO K15 duplicate) also finished, identical to the laptop value. Grier OK'd the cancels 12-14: 87 redundant copies cancelled (81 Fir, 6 Rorqual incl. 2 running), list in v3_jobs/cancelled_20261214.txt.
Still open beyond v3: H34 STO 1e6 LUCJ K30 (Fir 7361104 running; Nibi 29411239 pending), H42 STO/TZ 1e6 LUCJ 20-it K30 (Nibi 29265099/29265100 TIMEOUT at the 7 d maximum 12-14, not resubmitted: an identical run cannot finish, as for the H34 20-it rows), H42 DZ 1e6 LUCJ 20-it K30 (Nibi 29265098 TIMEOUT at 5 d twice -> resubmitted 30364449 at 7 d, 1200G, rrg; scripts in v3_jobs/nibi_resubmit_20261214/). HCI: H50 DZ 1e-5 done (26614740); H50 DZ 1e-6 OUT_OF_MEMORY at 6 TB (26614741; 6 TB is Nibi's largest node, not resubmitted); H34 TZ 1e-6 running; 3 acene HCI pending.

**12-01:** the dLUCJ QPD sign and alpha/beta fixes make every dLUCJ SQD energy computed from the old `_counts.npz` obsolete. All dLUCJ results are being recomputed from `_signed_counts.npz` as `*_v3_abs_energy_*` (abs weights, sqd_seed 12345, saved FCIDUMP; scripts in `experiments/v3_jobs/`). LUCJ results are unaffected and keep their v2 files.

## v3 dLUCJ reruns (main text and SI chain/acene tables)

| Result set | Copies |
|---|---|
| H2, H10 8e4 (6 runs) | done on the laptop 12-01, identical to v2 |
| Diatomics, PySCF (280) + Fulqrum closed shells (72) | done on the laptop 12-01 (v3_local_diatomics.py) |
| Fir v3 1e6 backlog duplicated to Nibi rrg (12-11) | 41 Nibi jobs 30119412–30119463 (v3_jobs/nibi_rrg-jacobsen-ab_firdup/, ids in v3_jobs/jobids_nibi_firdup_20261211.txt): all pending 1e6 dLUCJ H42, H50, polyacenes. Fir copies stay queued. |
| Fir v3 backlog duplicated to Nibi rrg (12-09) | 43 Nibi jobs 29927779–29927821 (v3_jobs/nibi_rrg-jacobsen-ab_firdup/, ids in v3_jobs/jobids_nibi_firdup_20261209.txt): all 28 pending 8e4 dLUCJ (H42, H50, polyacenes) + the 15 H34 1e6 aachen 10-iteration runs. Fir copies stay queued (no cancels); keep the first to finish. |
| Diatomics, Dice on signed counts (280, SI solver comparison) | Nibi rrg 29849050–59 (10 packed jobs, 8 ranks, 24 h; diatomic_dice_v3_nibi.py), submitted 12-08. Test 29847840 passed (BB STO/QZ) after switching Dice to `srun --mpi=pmix --overlap`; plain mpirun fails in Nibi jobs (29846833). |
| H18 8e4, all 9 | done on the laptop 12-03/12-04 (Nibi 29261891/93/94/95/1900/01/02/03/04), within 0.01 mEh of v2. Rorqual 28292814–22 cancelled |
| H26, H34 8e4, K10/15/20, 3 bases (18 runs) | **Done on the laptop 12-07 (11):** H26 STO K10, DZ K10/K15, TZ K10/K15 (Nibi 29261845/46/47/72/73); H34 STO K10/K20, DZ K10 (Nibi 29261877/88/78; Rorqual 28292833 STO K10 also done). Rorqual copies of these cancelled 12-07 (28292823/26/29, 28554150/53/60). **Still open (7):** H26 STO K15 (Rorqual 28554147 pending), H26 STO K20 (Nibi 29261874 running 5.6 d / 7 d · Rorqual 28292825), H26 DZ K20 (Nibi 29261875 · Rorqual 28292828), H26 TZ K20 (Nibi 29261876 · Rorqual 28292832), H34 TZ K10 (Nibi 29261879 TIMEOUT at 40 h → 29738434 at 7 d · Rorqual 28292839 running, 40 h limit), H34 STO/DZ/TZ K15 (Nibi 29261880/81/87 TIMEOUT at 59 h → 29738435/36/37 at 7 d · Rorqual 28554157/64/90), H34 DZ/TZ K20 (Nibi 29261889/90 running, 89 h limit, likely to time out · Rorqual 28554179/213). |
| H34/H42/H50 1e6, H42/H50 8e4, polyacenes (93 runs) | Fir 7769960–7770054 (submitted 12-01; IDs in v3_jobs/jobids_fir_20261201.txt) · 12-04: 4 TIMEOUT (7769976 H42 8e4 STO K10 at 15 h, 7769985/86 H42 1e6 STO/DZ K10 at 14 h, 7770036 dodecacene 1e6 K10 at 12 h). v3 runs are ~1.4x slower per iteration than v2 plus several hours more setup, so the Fir limits are too short. Resubmitted at 2.5x: 8507503 (38 h), 8507504/05 (36 h), 8507506 (30 h). Later 12-04 (Grier: make sure everything has adequate resources): the other 78 pending Fir v3 jobs were cancelled and resubmitted at 2.5x their limits (cap 7 d), the 5 running ones got 2.5x copies (8514782–86), and the 6 already at 7 d were kept. Old→new IDs in v3_jobs/jobids_fir_resubmit_20261204.txt. 12-07 done on the laptop: H42 8e4 DZ K10 (7769977), H42 1e6 STO/DZ K15 (7769988/90), dodecacene 1e6 K15 (7770037); their 2.5x copies 8514783–86 cancelled. 7770010 (H50 1e6 STO K10) TIMEOUT, copy 8514782 pending. |
| H34 1e6 aachen dLUCJ, 20 iterations, K10–30, 3 bases (15 runs, SI Table S12) | Nibi rrg 29265102–29265116 (520–1500G, 7 d). Done on the laptop 12-07: STO K10/K20, DZ K10, TZ K10/K15 (29265102/04/07/12/13). Other 10 running (3.5–5.2 d). 12-09: 29265116 (cc-pVTZ K30) TIMEOUT at the 7 d limit, still in SCF output only (no iteration log), not resubmitted: an identical run cannot finish in 7 d. Row dropped from SI Table S12 (not needed, Grier 12-09). |

## LUCJ, needed for the main text

| Result | Copies |
|---|---|
| H26 cc-pVDZ 8e4 quebec LUCJ, 10 it, K15 | **Done on the laptop 12-07** (Nibi 29265101) |
| H34 STO-3G 1e6 pittsburgh LUCJ, 10 it, K30 | Rorqual 25451945 TIMEOUT at 7 d (12-03) · Fir 7361104 (192 cores, 740G, pending) · Nibi rrg 29411239 (192 cores, 1000G, 7 d, submitted 12-03 as backup). Nibi 29120011 cancelled 12-01. |
| H34 cc-pVTZ 1e6 pittsburgh LUCJ, 10 it, K30 | **Done on the laptop 12-07** (Fir 6363959, -17.587609; FAILED state is the cosmetic SLURM_TMPDIR rm) |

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
| H34 STO-3G 8e4 pittsburgh dLUCJ uniform-random control (114,800 strings, v3 settings), K10/15/20 (Arno 11-27 pt 5) | K10 done on the laptop 12-04 (Nibi 29414394, 23.9% of the DMRG correlation energy) · K15/K20 done on the laptop 12-07 (Nibi 29414395/96) |
| H2–H50 8e4 pittsburgh dLUCJ **unsigned** counts (alpha/beta order corrected) = hardware uncoupled control, signed vs unsigned side by side (Arno 12-07 pt 2). Same v3 pipeline (abs, seed 12345, saved FCIDUMP), counts `*_UNSIGNED_counts.npz` from qpd_unsigned_counts.py. K10 at 20000 spb for H18–H50, K15 at 10000 spb for H2/H10 (the v3 settings of those runs). | H2/H10 (6) running on the laptop (unsigned_jobs/local/) · H18–H50 (15) Nibi rrg 29739696–29739729 (submitted 12-07, IDs in unsigned_jobs/jobids_nibi_20261207.txt) |

## Classical references

| Result | Copies |
|---|---|
| DMRG M=2000, H34 STO-3G / cc-pVDZ / cc-pVTZ | **All three done, on the laptop 12-07** in classical_data/hchains/dmrg_m2000/ (Fir 6364491/92/93). classical_refs.csv not yet updated. |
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
