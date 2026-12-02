# Post-processing env on new Alliance clusters (Rorqual, Narval, Trillium)

Mirrors Fir's `env_distributed_LUCJ` (`req_dlucj.txt` is Fir's `pip freeze` minus dlucj/fulqrum/dice).

1. Login node, light work only: `bash fetch_sources.sh <scratch>` clones Fulqrum at 433456c and downloads the wheels
   (compute nodes have no internet).
2. Build in a job, never on the login node: `sbatch build_env.sbatch` (Trillium: `build_env_trillium.sbatch`,
   whole-node debug partition; `$HOME` is read-only on its compute nodes, so caches go to scratch). Ends with `ENV OK`.
3. Jobs use `PYTHONPATH=<scratch>/distributed_LUCJ` for dlucj, as on Fir.

`trillium_pack.csv` maps the 46 Fir v2 jobs (with their cancelled Fir job IDs) to the 17 packed Trillium nodes.
Rorqual/Narval builds (25251879, 7504769) are queued behind the Quebec power outage until 2026-11-03.

## Duplicate-then-cancel (dedup)

Duplicated jobs are listed in pairs CSVs (`random_control_duplicates_20261102.csv`, `v2_jobs/v2_duplicates_20261102.csv`).
`python cluster_setup/dedup_duplicates.py <csvs> [--apply]` (from `experiments/`) cancels the pending copy once the other starts.
On the desktop, `bash cluster_setup/desktop_dedup_setup.sh` installs the ssh blocks, `alliance-up`, and an hourly cron of
`dedup_cron.sh` (log: `~/dedup.log`). The sockets still need opening by hand (Duo) after every reboot or network drop.
