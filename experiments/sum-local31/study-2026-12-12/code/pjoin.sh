#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile_protected(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@"; }
compile_protected -o "$BINDIR"/locks locks.cpp & px=$!
compile_protected -o "$BINDIR"/e_scalar -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt liftedsearch.cpp & ps=$!
compile_protected -o "$BINDIR"/protect liftedsearch.cpp
wait "$px";wait "$ps"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp locks.cpp localbasis.hpp reveal.hpp companion.hpp pjoin.py pjoin.inc bigger.hpp lifted.hpp pjoinplan.py liftedsearch.cpp protect.hpp protectplan.py pjoinrun.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u pjoinrun.py "$1" qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py pjoinrun.py "$1"
date -u
