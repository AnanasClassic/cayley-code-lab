#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile_fold_method(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@"; }
compile_fold_method -o "$BINDIR"/impulse impulse.cpp & pm=$!
compile_fold_method -o "$BINDIR"/policy policy.cpp & pp=$!
compile_fold_method -o "$BINDIR"/fold_scalar -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt fold.cpp & ps=$!
compile_fold_method -o "$BINDIR"/fold fold.cpp
wait "$pm";wait "$pp";wait "$ps"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp family.inc policy.cpp impulse.cpp foldrun.py fold.cpp fold.inc foldplan.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u foldrun.py "$1" qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py foldrun.py "$1"
date -u
