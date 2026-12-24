#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized -o "$BINDIR"/basisprobe pointprobe.cpp & pid=$!
"$py" -u pointcases.py "$1" check
wait "$pid"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp neighbase.hpp projective.cpp pointprobe.cpp projective.hpp budgetlaw.hpp allocprobe.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py allocprobe.py "$1"
date -u
