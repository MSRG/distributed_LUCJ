#!/bin/bash
salloc --time=0-2:00:00 --account=rrg-jacobsen-ab --job-name="setup" --ntasks-per-node=1 --cpus-per-task=64 --mem-per-cpu=1GB
