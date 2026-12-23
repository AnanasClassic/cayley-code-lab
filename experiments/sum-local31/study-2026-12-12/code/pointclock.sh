#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile_point_method(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$@"; }
compile_point_method -o "$BINDIR"/pointscalar -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt projective.cpp & ps=$!
compile_point_method -o "$BINDIR"/projective projective.cpp & s=$!
compile_point_method -o "$BINDIR"/pointlegacy pointlegacy.cpp & pl=$!
"$py" -u pointcases.py "$1" check
wait "$ps";wait "$s";wait "$pl"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp neighbase.hpp allocationwalk.cpp pointlegacy.cpp budgetlaw.hpp projective.cpp projective.hpp pointrun.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u pointrun.py "$1" qa
if [ "$1" != pointdev ];then export POINT_FLOOR=1;fi
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py pointrun.py "$1"
date -u
