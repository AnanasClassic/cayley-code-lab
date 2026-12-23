#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$1".cpp -o "$BINDIR"/"$1"; }
compile energetic & pm=$!
compile mixbig & pl=$!
compile temper
wait "$pm";wait "$pl"
sha256sum "$BINDIR"/* mixbig.cpp temper.cpp wide.cpp wide.hpp energetic.cpp energy_run.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u energy_run.py "$1" qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py energy_run.py "$1"
date -u
