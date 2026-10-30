#!/bin/bash
# Wait for the desktop HCI queue, then copy any new Energy_hci_*.csv to Nibi without overwriting Nibi's files.
cd "$(dirname "$0")"
while pgrep -f "run_hci_desktop[.]sh" >/dev/null; do sleep 60; done
rsync -a --ignore-existing --include="*/" --include="Energy_hci_*.csv" --include="hci_*_desktop.log" --exclude="*" \
    hchains nacenes nibi:/scratch/gjones/distributed_LUCJ/classical_data/ && echo "$(date '+%F %T') synced to nibi" || echo "$(date '+%F %T') sync FAILED (ssh socket?)"
