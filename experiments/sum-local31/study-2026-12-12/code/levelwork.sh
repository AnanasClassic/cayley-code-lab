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
compile levelwork
wait "$pm"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp energetic.cpp levelwork.cpp levelworkrun.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u levelworkrun.py "$1" qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py levelworkrun.py "$1"
date -u
