#!/bin/bash
# Hourly from cron on the desktop (see desktop_dedup_setup.sh): cancel the pending copy of each duplicated job
# whose other copy has started. Hosts whose ssh socket is down are skipped by dedup (their jobs show as '?').
cd "$(dirname "$0")/.." || exit 1
echo "=== $(date '+%F %T')"
for h in nibi fir trillium narval rorqual; do ssh -O check $h 2>/dev/null || echo "socket down: $h (run alliance-up)"; done
git pull -q --ff-only 2>/dev/null || echo "git pull failed; using the local pairs files"
python3 cluster_setup/dedup_duplicates.py random_control_duplicates_20261102.csv v2_jobs/v2_duplicates_20261102.csv --apply
