#!/bin/bash
salloc --time=0-2:00:00 --account=rrg-jacobsen-ab --job-name="'LUCJ/STO-3G/H18'" --nodes=1 --ntasks=4 --cpus-per-task=4 --mem=100G
