#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile_harris_method(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@"; }
compile_harris_method -o "$BINDIR"/hs_scalar -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt tangent.cpp & ps=$!
compile_harris_method -o "$BINDIR"/harris tangent.cpp
wait "$ps"
if [ "$1" != "tangentdev" ]; then compile_harris_method -o "$BINDIR"/impulse impulse.cpp;fi
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp family.inc foldtest.inc foldrun.py harrisgen.py tangent.cpp tangent.inc harrisplan.py tangentrun.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u tangentrun.py "$1" qa
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py tangentrun.py "$1"
date -u
