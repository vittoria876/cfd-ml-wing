#!/bin/bash
# Usage: run_model.sh <model> <angle1> <angle2> ...
# Runs each angle with the given turbulence model (SA or SSTLM), initialised
# from the converged SST case at the same angle (naca0012_a<angle>).
model=$1; shift
name=$(echo $model | tr 'A-Z' 'a-z')
for a in "$@"; do
  cd ~/cfd-ml-wing/scripts
  python3 setup_case.py --alpha $a --model $model --iters 500 > /dev/null
  cd ~/cfd-ml-wing/cases/${name}_a$a
  mapFields ../naca0012_a$a -consistent -sourceTime latestTime > log.mapFields 2>&1
  simpleFoam > log.stage1 2>&1 || { echo "$model alpha $a: stage 1 FAILED"; continue; }
  cp system/fvSchemes.2nd system/fvSchemes
  cp system/fvSolution.2nd system/fvSolution
  foamDictionary -entry endTime -set 6000 system/controlDict > /dev/null 2>&1
  simpleFoam > log.stage2 2>&1 || { echo "$model alpha $a: stage 2 FAILED"; continue; }
  echo "$model alpha $a: done ($(date +%H:%M))"
done
