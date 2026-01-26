#!/bin/bash

for i in H34*post_process.e*; do
  echo "------------------------------"
  echo "Processing: $i"
  
  # 1. Split the string 'i' by underscores into an array
  IFS='_' read -ra PARTS <<< "$i"

  # 2. Assign the variables using the array indices
  molecule="${PARTS[0]}"
  basis="${PARTS[1]}"
  method="${PARTS[6]}"

  # 3. Extract the number from 'L1' (removes 'L' from the start)
  layers="${PARTS[2]#L}"

  # 4. Extract the job ID (removes everything up to the last 'e')
  jobid="${i##*e}"

  # Display results
  echo "molecule=$molecule"
  echo "basis=$basis"
  echo "Layers=$layers"
  echo "method=$method"
  echo "jobid=$jobid"
  echo "$(tail -n 1 $i)"
  echo 
  echo "$(seff $jobid)"
done
