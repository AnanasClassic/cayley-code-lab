#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -o "$BINDIR"/quotientcheck quotientcheck.cpp & pid=$!
g++ -std=c++17 -O3 -march=native -Wall -Wextra -o "$BINDIR"/separate separate.cpp
wait "$pid"
sha256sum "$BINDIR"/* assureholdplan.py separate.cpp quotient.hpp "$1".json results/"$1"/plan.json
"$py" uniformcases.py| "$BINDIR"/quotientcheck
SPECTRA="$BINDIR"/separate "$py" certcheck.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py assurerun.py "$1"
date -u
