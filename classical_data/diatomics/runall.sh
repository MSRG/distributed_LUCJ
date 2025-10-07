#!/bin/bash
export OPENBLAS_CORETYPE=generic
export OPENBLAS_NUM_THREADS=64
export OMP_NUM_THREADS=64

files=$(find . -name "*py")
topdir=$(pwd)
for i in $files; do
 fullpath=$i
 dirpath=`dirname ${i}`
 cd $dirpath
 #echo $PWD
 python3 input.py
 cat Energy.csv
 cd $topdir
done
