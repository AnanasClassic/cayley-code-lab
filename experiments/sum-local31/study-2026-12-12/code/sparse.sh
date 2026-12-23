#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH=$HOME/minweight-study-20261210/build/core-deps
py=$HOME/.local/bin/python3.12
export STUDY_QDIST_BACKEND=core PYTHONDONTWRITEBYTECODE=1
date -u
hostname
lscpu |sed -n '1,17p'
if [ "$COMPILE" = 1 ]; then
 g++ -O3 -march=native -std=c++17 -Wall -Wextra tilted.cpp -o build/tilted
 sha256sum tilted.cpp wide.cpp wide.hpp build/tilted build/wide
 for f in spdev000 spdev005 spdev015; do
  VALIDATE=1 ROUNDS=300 build/tilted "inputs/$f.txt" td-75-0-24-0-13-50-128 4401 30 | tail -2
 done
fi
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u sparserun.py "$@"
date -u
