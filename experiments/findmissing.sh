#!/bin/bash
while read -r f; do
    dest="${f#./}"
    echo "scp \"$f\" gjones@nibi.alliancecan.ca:/home/gjones/scratch/distributed_LUCJ/experiments/$dest"
done < missing.txt > missingfiles.sh

chmod +x missingfiles.sh
