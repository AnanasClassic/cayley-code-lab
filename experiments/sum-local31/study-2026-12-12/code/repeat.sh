#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
dst=build/distance-$SLURM_JOB_ID
mkdir -p "$dst"
export DIRECT_EXE=$dst/direct
g++ --version | head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized direct.cpp -o "$DIRECT_EXE"
"$py" -u acmfull.py "$dst"
sha256sum "$DIRECT_EXE" direct.cpp layer.cpp layers.hpp wide.hpp cover_core.hpp allocation.hpp packing.hpp profile.hpp dual.hpp distrepeat.py directaudit.py
VALIDATE=1 "$py" directaudit.py 54
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py distrepeat.py "$@"
date -u
