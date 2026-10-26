#!/bin/bash
# Usage: run_case.sh <case> [source_case|none] [end_time]
# Runs stage 1 + stage 2 in an existing case folder, optionally initialised
# from a converged source case (same mesh) with mapFields.
case=$1; src=${2:-none}; end=${3:-6000}
cd ~/cfd-ml-wing/cases/$case || { echo "$case: folder not found"; exit 1; }
if [ "$src" != "none" ]; then
  mapFields ../$src -consistent -sourceTime latestTime > log.mapFields 2>&1 \
    || { echo "$case: mapFields FAILED"; exit 1; }
fi
simpleFoam > log.stage1 2>&1 || { echo "$case: stage 1 FAILED"; exit 1; }
cp system/fvSchemes.2nd system/fvSchemes
cp system/fvSolution.2nd system/fvSolution
foamDictionary -entry endTime -set $end system/controlDict > /dev/null 2>&1
simpleFoam > log.stage2 2>&1 || { echo "$case: stage 2 FAILED"; exit 1; }
echo "$case: done ($(date +%H:%M))"
