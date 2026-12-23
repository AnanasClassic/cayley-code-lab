#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=$(mktemp -d "$PWD/build/$1-$SLURM_JOB_ID-XXXXXXXX")
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized -o "$BINDIR"/geosearch geosearch.cpp
sha256sum "$BINDIR"/geosearch geosearch.cpp *.hpp matwork.sh matworkrun.py matdriver.py "$1".json results/"$1"/plan.json
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py matworkrun.py "$1"
date -u
