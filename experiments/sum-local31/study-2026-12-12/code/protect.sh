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
compile_protected -o "$BINDIR"/e_scalar -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt protect.cpp & ps=$!
compile_protected -o "$BINDIR"/protect protect.cpp
wait "$px";wait "$ps"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp locks.cpp localbasis.hpp reveal.hpp companion.hpp protectgen.py protect.cpp protect.hpp protectplan.py protectrun.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u protectrun.py "$1" qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py protectrun.py "$1"
date -u
