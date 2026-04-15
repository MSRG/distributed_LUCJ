#!/bin/bash
salloc --time=0-2:00:00 --account=rrg-jacobsen-ab --job-name="setup" --nodes=1 --ntasks=4 --cpus-per-task=4 --mem=16G
