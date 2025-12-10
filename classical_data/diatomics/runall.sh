#!/bin/bash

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
