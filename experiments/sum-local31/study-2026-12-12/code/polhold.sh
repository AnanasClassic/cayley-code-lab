#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$1".cpp -o "$BINDIR"/"$1"; }
compile impulse & pm=$!
compile policy
wait "$pm"
sha256sum "$BINDIR"/* temper.cpp wide.cpp wide.hpp family.inc policy.cpp impulse.cpp polholdrun.py polhold.json tables/poltrain-winners.json results/polhold/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u polholdrun.py qa
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py polholdrun.py "$1"
date -u
