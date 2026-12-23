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
jobs=()
for b in blendmeter aid braid duo mirror;do
    name="${b%meter}"
    compile_distance_method -o "$BINDIR/$name" "$b.cpp" & jobs+=("$!")
done
compile_distance_method -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/y_scalar mirror.cpp
for j in "${jobs[@]}";do wait "$j";done
sha256sum "$BINDIR"/* lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp neighbase.hpp blendmeter.cpp mirror.cpp aid.cpp aid.inc braid.cpp braid.inc duo.cpp duo.inc tablerun.py tableplan.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u tablerun.py "$1" replay
export FLOOR_WORK=1
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py tablerun.py "$1"
date -u
