#!/bin/bash

find . -name run.sh -execdir sbatch {} \;
