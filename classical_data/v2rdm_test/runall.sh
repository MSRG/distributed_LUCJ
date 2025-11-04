#!/bin/bash
dirs=$(find . -maxdepth 1 -type d -name 'H*' | sort -V)
for i in $dirs; do
  echo $i
  [ -d "$i" ] || continue
  system=$(basename "${i#./}")
  echo $system
  # Copy run file to directory
  cp run.sh $i
  # Go to directory, change the name, run, print energies to screen
  cd $i
  sed -i "s/Hn/${system}/g" run.sh
  bash run.sh
  cat energies.csv
  cd ../
done
