# Handoff — 2026-10-28 (laptop → desktop)

Grier closed the laptop. These notes pick up the work there. Laptop memory notes are copied to
`~/.claude/projects/-home-grierjones-distributed-LUCJ/memory/` on the desktop. Read
`arno-feedback-2026-10-26.md`, `random-control-build-2026-10-22.md`,
`dlucj-recombination-fix-2026-10-28.md` and `slater-merge-check-2026-10-28.md` first.

## Hard rules
- Never run `sbatch`/`salloc`/`scancel` on any cluster without Grier's explicit approval in this session.
- Nibi: `ssh nibi` (ControlMaster socket already open on the desktop). Fir has no socket from the desktop;
  Grier must open one (Duo) if Fir is needed.
- Commit directly on `main`. Do not push large counts through GitHub (rsync them between machines instead).
- Do not `git add -A` on Fir or Nibi blindly. Stage named paths only.

## State of the machines (all at commit 12ebfb16 unless noted)
- **GitHub / desktop / laptop:** 12ebfb16 (plus this file).
- **Fir** (`~/scratch/distributed_LUCJ`): 12ebfb16, clean. `classical_data/` was missing on disk and is restored.
  Fir cannot reach GitHub (no key); update it by `git push` from a machine with a Fir socket into
  `refs/remotes/origin/main`, then run `git reset --mixed origin/main` on Fir.
- **Nibi** (`/scratch/gjones/distributed_LUCJ`): HEAD is still **047208cc**, and origin/main is fetched (12ebfb16).
  The working tree already has the 12ebfb16 counts files (identical content), but `dlucj/*.py` is deliberately
  still the OLD version. 98 RANDOM random-control jobs are queued or running and import `dlucj` at start.
  Update Nibi's code only after the new pair (generallucj.py + fulqum_sqd.py, which must go together) is validated
  on a real Fulqrum post-processing run. Validate in a separate `git worktree` with `PYTHONPATH` pointed at it, e.g.
  `experiments/local_test_H10_postprocess.py`. Then `git reset --mixed origin/main && git checkout -- dlucj experiments`.

## Jobs
- Random control (Arno's priority 1): 98 jobs on Nibi (`rrg-jacobsen-ab`). 61 original jobs (24883290–24883383);
  37 resubmitted 2026-10-28 (25253032–25253070) after the Initialize fix. The mapping is in
  `experiments/random_control_jobids.txt`. The fix inserted `initlucj.runjobs = False` and
  `initlucj.fcidump_file = None` before `initlucj.Initialize()` in all `RANDOM_*post_process.py`, because commit
  047208cc made Initialize read attributes that are only set in `__call__`.
- **Fir diatomic-solver reruns (560, IDs 1021353–1022556, `def-jacobsen_cpu`): ALL FAILED SILENTLY.** sacct says
  COMPLETED in ~30 s, but every `.e` log shows `MPI_Init_thread` aborting (OpenMPI was not built with Slurm PMI on
  Fir), and the run script still prints "Done.". No results were produced. Fix the launcher (e.g. `srun --mpi=pmix`,
  or run without `mpirun`, or load Fir's matching openmpi module), test ONE job interactively or with Grier's approval,
  then ask Grier before resubmitting.
- Nibi calibrations: 24587983/84/85 running; H42 calibration 24606058 pending. Arno asked to hold low-priority work.
  Grier has not yet decided whether to hold 24606058 or cancel the running three.
- HCI reruns 24584409–11: held.
- `v2_*` batch-fixed reprocessing (892 scripts on Nibi): submitted and then fully cancelled 2026-10-28 because they
  were oversized. Nothing from v2 is queued.

## Fair share (2026-10-28)
- Nibi `rrg-jacobsen-ab_cpu`: group LevelFS 0.39; gjones 0.06 and 97% of the group's usage. Allocation is 957
  core-eq ≈ 5 node-days/day (Alliance support confirmed there will be no priority bump).
- Nibi `def-jacobsen_cpu`: LevelFS 1.39 (good). Avoid `def-fekl_cpu` (0.03).
- Fir `def-jacobsen_cpu`: the group's share is essentially unused (top priority). Fir `/project/def-jacobsen` is
  at 481K/500K inodes, so use Fir scratch. Fir nodes have 768 GB; the time limit is 7 days.
- Measured usage of 671 completed jobs: H42, H50 and polyacenes use 1–4% CPU on 64 cores, 115–510 GB, median
  12–16 h, max ≤46 h. H18 and H34 use ~30% CPU, ≤470 GB, ≤85 h. H26 uses 57–71% CPU, up to 1.9 TB
  (cc-pVDZ/TZ at 144 cpus; possibly worker duplication), 41–115 h.

## TASK A — Table S8 recompute from corrected counts (read-only, ~20–40 min)
The per-shot recombination fix (f6df3020) re-extracted all dLUCJ counts. The share of the candidate pool that
overlaps the old one: H42 identical; H34 95.8%; H10/H18/H26 2–13%; diatomics 24.7%. LUCJ is unaffected.
Recompute the HF-singles / same-spin-doubles / mean-excitation-level diagnostics (`experiments/counts_diagnostics.py`)
on Nibi's corrected counts (backups of the old counts are in `experiments/bak_counts_20261028/`). Produce a
before/after table per system. Check specifically: the H42 zero-singles result (lower bound ~0.29%), the H34 80k
upper bound (0.37%), and H34 dLUCJ 74–84% vs LUCJ 34–49% recovery. Run on the Nibi login node only if it is light;
otherwise ask Grier.

## TASK B — Resized + split v2 job list (generate only, DO NOT submit)
Edit `experiments/repostprocess_v2.py` (it generates `v2_*` scripts):
- **Per-system resources:** 4–8 cpus. Memory ≈1.3× the measured peak above. Wall time ≈1.5× the measured max
  (about 2 days for H42/H50/acenes, about 4 days for H34, 5 days for H26).
- **Account split:**
  - Nibi `rrg-jacobsen-ab`: H26 (large memory) and part of H34.
  - Nibi `def-jacobsen`: H2/H10/H18 and diatomics.
  - Fir `def-jacobsen`: H42, H50, polyacenes, and the rest of H34. This needs the H42/H50/acene counts rsynced
    Nibi→Fir scratch; Grier must open a Fir socket from the desktop.
- **Priority order:** manuscript H-chain set (H2, H10, H18, H26, H34, H42, H50; no H14) at all reported K, for LUCJ,
  dLUCJ and the same single aggregation rule → polyacenes → diatomics.
- All v2 jobs must use the corrected counts and the new dlucj code.
- Estimate total node-days per account and show Grier the list. Rough estimate: the full set is ~170 node-days vs
  ~80 available before the Nov 13 freeze, so propose what slips.

## Other findings to report to Arno (drafts given to Grier in chat; not yet sent)
- Slater-determinant merge: production dLUCJ g_alpha at H26 STO-3G = 1841 = the unmerged count. With ffsim
  MergeOrbitalRotations it would be 1037 (−804, −44%). Cause: `cutcircuit` runs `decompose(reps=2)` before cutting,
  so PRE_INIT never sees the ffsim gates. The uncut LUCJ baseline DID get the merge.
- Devices: the H34 80k comparison is cross-device (dLUCJ ibm_pittsburgh vs LUCJ ibm_quebec). At 1M, H34/H42/H50
  ran LUCJ on pittsburgh and dLUCJ on aachen. The 0.29–0.37% interval combines pittsburgh (H34) and aachen (H42).
  Median 2Q error / EPLG at run time needs IBM calibration history by run date; the IBM token has expired.
- The Alliance help-desk follow-up (questions about using def accounts, 2 TB nodes, temporary supplement) is drafted,
  not sent.
