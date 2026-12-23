#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
export COVER_EXE=build/cov-$SLURM_JOB_ID
g++ --version | head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized coverdense.cpp -o "$COVER_EXE"
sha256sum "$COVER_EXE" coverdense.cpp wide.hpp allocation.hpp packing.hpp profile.hpp dual.hpp covergrid.py coveraudit.py
VALIDATE=1 "$py" coveraudit.py 54
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py covergrid.py "$@"
date -u
