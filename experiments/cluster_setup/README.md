# Post-processing env on new Alliance clusters (Rorqual, Narval, Trillium)

Mirrors Fir's `env_distributed_LUCJ` (`req_dlucj.txt` is Fir's `pip freeze` minus dlucj/fulqrum/dice).

1. Login node, light work only: `bash fetch_sources.sh <scratch>` clones Fulqrum at 433456c and downloads the wheels
   (compute nodes have no internet).
2. Build in a job, never on the login node: `sbatch build_env.sbatch` (Trillium: `build_env_trillium.sbatch`,
   whole-node debug partition; `$HOME` is read-only on its compute nodes, so caches go to scratch). Ends with `ENV OK`.
3. Jobs use `PYTHONPATH=<scratch>/distributed_LUCJ` for dlucj, as on Fir.

`trillium_pack.csv` maps the 46 Fir v2 jobs (with their cancelled Fir job IDs) to the 17 packed Trillium nodes.
Rorqual/Narval builds (25251879, 7504769) are queued behind the Quebec power outage until 2026-11-03.
