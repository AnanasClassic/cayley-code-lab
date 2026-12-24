#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile_alloc_method(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@"; }
compile_alloc_method -o "$BINDIR"/alloc_scalar -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt allocationwalk.cpp & ps=$!
compile_alloc_method -o "$BINDIR"/alloc allocationwalk.cpp & s=$!
"$py" -u allocationcases.py "$1" check
wait "$ps";wait "$s"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp neighbase.hpp allocationwalk.cpp quota.inc quotalaw.hpp allocrun.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u allocrun.py "$1" qa
if [ "$1" != allocdev ];then export FLOOR_WORK=1;fi
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py allocrun.py "$1"
date -u
