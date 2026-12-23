#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized -o "$BINDIR"/rebuild rebuild.cpp
sha256sum "$BINDIR"/* rebuild.cpp rebuildhold.sh rebuildrun.py suiteplan.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u rebuildmake.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u rebuildrun.py "$1" qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py rebuildrun.py "$1"
date -u
