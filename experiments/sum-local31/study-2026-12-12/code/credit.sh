#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu |sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized credit.cpp -o "$BINDIR"/wave &
pid=$!
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt credit.cpp -o "$BINDIR"/simple
wait "$pid"
sha256sum "$BINDIR"/* credit.cpp creditrun.py creditcheck.py wide.hpp packing.hpp
"$py" creditcheck.py "$BINDIR"/wave
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py creditrun.py "$@"
date -u
