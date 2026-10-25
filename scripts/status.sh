#!/bin/bash
# Latest iteration, CD and CL for each case (numbers = naca0012_a<angle>)
for c in "$@"; do
  [[ $c =~ ^[0-9]+$ ]] && c=naca0012_a$c
  d=~/cfd-ml-wing/cases/$c/postProcessing/forceCoeffs1
  [ -d $d ] || { echo "$c : not started"; continue; }
  f=$d/$(ls $d | sort -n | tail -1)/coefficient.dat
  tail -n 1 $f | awk -v c=$c '{print c, ": iter", $1, "  CD", $2, "  CL", $5}'
done
