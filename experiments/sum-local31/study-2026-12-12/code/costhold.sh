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
compile_distance_method -o "$BINDIR"/costrecords costrecords.cpp & pm=$!
compile_distance_method -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/c_scalar costrecords.cpp
wait "$pm"
if [[ "$1" != "costdev" ]];then 
    compile_distance_method -o "$BINDIR"/locks locks.cpp
    compile_distance_method -o "$BINDIR"/bundle bundle.cpp
fi
sha256sum "$BINDIR"/* lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp neighbase.hpp blendmeter.cpp locks.cpp costrecords.cpp localbasis.hpp reveal.hpp costholdrun.py costplan.py costholdplan.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u costholdrun.py "$1" replay
if [[ "$1" != "costdev" ]];then export FLOOR_WORK=1;fi
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py costholdrun.py "$1"
date -u
