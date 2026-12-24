#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
export PYTHONDONTWRITEBYTECODE=1
date -u
hostname
lscpu |sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
pids=()
for x in unified wide impulse temper; do
  g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$x".cpp -o "$BINDIR"/"$x" &
  pids+=($!)
done
for pid in "${pids[@]}";do wait "$pid";done
sha256sum "$BINDIR"/* unified.cpp reveal.hpp network.inc lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py panorun.py "$1"
date -u
