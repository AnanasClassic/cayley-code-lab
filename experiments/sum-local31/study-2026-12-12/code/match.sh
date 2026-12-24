#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
export PYTHONDONTWRITEBYTECODE=1
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile(){
    g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$@"
}
compile wide.cpp -o "$BINDIR"/wide & pw=$!
compile lanes.cpp -o "$BINDIR"/lanes & pl=$!
compile matched.cpp -o "$BINDIR"/matched & pm=$!
compile -DSCALAR -fno-tree-vectorize matched.cpp -o "$BINDIR"/m_scalar & ps=$!
wait "$pw";wait "$pl";wait "$pm";wait "$ps"
sha256sum "$BINDIR"/* lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp matched.cpp matchrun.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u matchrun.py "$1" replay
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py matchrun.py "$1"
date -u
