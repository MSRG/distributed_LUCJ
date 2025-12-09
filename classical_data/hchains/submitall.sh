#!/bin/bash
files=$(find . -type f -name "*py")
topdir=$(pwd)

for i in $files; do
    dirpath=$(dirname "$i")
   #cp "${topdir}/run.sh" "${dirpath}/run.sh"

    cd "$dirpath" || { echo "Cannot cd to $dirpath"; continue; }

    if [ -e "Energy.csv" ]; then
        echo "$PWD" >> "${topdir}/done.txt"
    else
        echo "Submitting from $PWD"
        sbatch --export=ALL,NAME="$dirpath" run.sh
    fi

    cd "$topdir" || exit
done

