#!/bin/bash
salloc --time=0-0:10:00 --account=rrg-jacobsen-ab --job-name="trash" --nodes=1 --ntasks=4 --cpus-per-task=1 --mem=10G
