#!/bin/bash

# Directory paths
SRC_DIR="../metadata"
DST_DIR="./metadata"

# Create destination directory if it doesn't exist
mkdir -p "$DST_DIR"

# List of IDs
IDS="
d415mjp8mjus73cbim10
d415mkolqprs73fjo51g
d415mpcdgcpc73ctqhh0
d415mq4dgcpc73ctqhi0
d415muh8mjus73cbime0
d415mv18mjus73cbimf0
d415n3sdgcpc73ctqhu0
d415n4sh4j8s73eg62gg
d415nap8mjus73cbimtg
d415nbp8mjus73cbimvg
d415nhp8mjus73cbin8g
d415nj18mjus73cbin9g
d415nqkh4j8s73eg63ag
d415nrkdgcpc73ctqip0
d415o318mjus73cbinrg
d415o3sdgcpc73ctqj2g
d415oc4dgcpc73ctqjc0
d415odh8mjus73cbio8g
d415oo8lqprs73fjo7g0
d415opcdgcpc73ctqjq0
d415p2sdgcpc73ctqk60
d415p3sdgcpc73ctqk80
d415pd8lqprs73fjo850
d415pfolqprs73fjo880
d415pt0lqprs73fjo8l0
d415pu4h4j8s73eg65e0
d415q8ch4j8s73eg65ng
d415qkp8mjus73cbiql0
d415qnch4j8s73eg668g
d415rc18mjus73cbirj0
d415re18mjus73cbirm0
d415s918mjus73cbisgg
d415sbch4j8s73eg67ug
d415tbolqprs73fjocdg
d415tl8lqprs73fjocmg
d415vf4dgcpc73ctqqt0
d415vih8mjus73cbj05g
d416148lqprs73fjog40
d41617sh4j8s73eg6ct0
d41641olqprs73fjoj2g
d41657kh4j8s73eg6go0
d416c218mjus73cbjce0
d416c7sdgcpc73ctr760
d416eich4j8s73eg6pog
d416eo8lqprs73fjotcg
d4177a4h4j8s73eg7ja0
d4179fsdgcpc73cts4qg
d419rfp8mjus73cbnfa0
d419vosh4j8s73egatgg
d41a0618mjus73cbnjvg
d41a6vsh4j8s73egb4ng
d41aamh8mjus73cbnung
d40ifbkv6o9s73cvsni0
"

# Loop through IDs and move files
for ID in $IDS; do
    SRC_FILE="$SRC_DIR/${ID}_meta.json"
    if [[ -f "$SRC_FILE" ]]; then
        mv "$SRC_FILE" "$DST_DIR/"
        echo "Moved $SRC_FILE"
    else
        echo "Missing: $SRC_FILE"
    fi
done

