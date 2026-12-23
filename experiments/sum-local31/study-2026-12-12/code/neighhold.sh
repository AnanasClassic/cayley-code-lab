#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
export PYTHONDONTWRITEBYTECODE=1
date -u;hostname
g++ -dM -E -march=native -x c++ /dev/null | grep -E '__AVX512VPOPCNTDQ__|__POPCNT__'
lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile(){
    g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@" neigh.cpp
}
compile -o "$BINDIR"/neigh & pm=$!
compile -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/n_scalar
wait "$pm"
sha256sum "$BINDIR"/* lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp neighbase.hpp neigh.cpp neighrun.py neighholdrun.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u neighholdrun.py "$1" replay
if [[ "$1" != "neighdev" ]];then export FLOOR_WORK=1;fi
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py neighholdrun.py "$1"
date -u
