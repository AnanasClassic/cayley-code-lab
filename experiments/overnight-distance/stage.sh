#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -c 0
echo "$(date -Is) $HOSTNAME $SLURM_JOB_ID $SLURM_CPUS_PER_TASK $1"
case "$1" in
 test)
  bash build.sh
  g++ -std=c++17 -O3 -march=x86-64-v3 tests.cpp -o tests
  ./tests
  OUT=pilot2 python3 -u night.py smoke
  OUT=pilot2 python3 -c 'from aux import *;assert probe(next(queries()));assert probe(list(queries())[1])'
  OUT=pilot2 python3 report.py
  OUT=integration python3 integration.py
  OUT=integration python3 report.py
  ./diagnosis inputs/CT_32.txt > pilot2/retention.csv
  ;;
 report) python3 -u report.py ;;
 aux) python3 -u aux.py ;;
 *) python3 -u night.py "$1" ;;
esac
date -Is
