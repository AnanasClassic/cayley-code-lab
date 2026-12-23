#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
date -u;hostname
dst=build/gap-$SLURM_JOB_ID
mkdir -p "$dst"
g++ -std=c++17 -O3 -march=native -Wall -Wextra gapcheck.cpp -o "$dst"/gap
sha256sum "$dst"/gap gapcheck.cpp gaprun.py inputs/kumar*.base
srun --kill-on-bad-exit=1 --cpu-bind=threads "$HOME"/.local/bin/python3.12 -u onecore.py gaprun.py "$dst"/gap
date -u
