#!/bin/bash
# Average CD and CL over the last 2000 iterations of each case, plus final y+
for c in "$@"; do
  d=~/cfd-ml-wing/cases/$c/postProcessing/forceCoeffs1
  f=$d/$(ls $d | sort -n | tail -1)/coefficient.dat
  last=$(grep -v '^#' $f | tail -1 | awk '{print $1}')
  echo "$c (iterations $((last-2000))-$last):"
  grep -v '^#' $f | awk -v s0=$((last-2000)) '$1>s0 {n++; s+=$2; ss+=$2*$2; c+=$5; cc+=$5*$5} END {m=s/n; k=c/n; printf "  CD = %.5f +- %.5f, CL = %.4f +- %.4f\n", m, sqrt(ss/n-m*m), k, sqrt(cc/n-k*k)}'
  grep "patch airfoil y+" ~/cfd-ml-wing/cases/$c/log.stage2 | tail -1
done
