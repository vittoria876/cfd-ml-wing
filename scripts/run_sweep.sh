#!/bin/bash
# Usage: run_sweep.sh <start_case> <angle1> <angle2> ...
# Runs each angle in turn, initialised from the previous converged case.
prev=$1; shift
for a in "$@"; do
  cd ~/cfd-ml-wing/scripts
  python3 setup_case.py --alpha $a --iters 500 > /dev/null
  cd ~/cfd-ml-wing/cases/naca0012_a$a
  mapFields ../$prev -consistent -sourceTime latestTime > log.mapFields 2>&1
  simpleFoam > log.stage1 2>&1 || { echo "alpha $a: stage 1 FAILED"; exit 1; }
  cp system/fvSchemes.2nd system/fvSchemes
  cp system/fvSolution.2nd system/fvSolution
  foamDictionary -entry endTime -set 6000 system/controlDict > /dev/null 2>&1
  simpleFoam > log.stage2 2>&1 || { echo "alpha $a: stage 2 FAILED"; exit 1; }
  echo "alpha $a: done ($(date +%H:%M))"
  prev=naca0012_a$a
done
