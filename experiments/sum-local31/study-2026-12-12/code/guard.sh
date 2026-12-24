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
function compile_distance_method(){
    g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@"
}
compile_distance_method -o "$BINDIR"/bundle bundle.cpp & r=$!
compile_distance_method -o "$BINDIR"/guards guards.cpp & pm=$!
compile_distance_method -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/g_scalar guards.cpp
wait "$pm";wait "$r"
sha256sum "$BINDIR"/* lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp neighbase.hpp bundle.cpp guards.cpp companion.hpp localbasis.hpp reveal.hpp guardrun.py guardplan.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u guardrun.py "$1" replay
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py guardrun.py "$1"
date -u
