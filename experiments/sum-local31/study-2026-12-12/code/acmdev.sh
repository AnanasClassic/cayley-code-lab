#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
hostname
lscpu |sed -n '1,17p'
dst=build/acmdev
"$py" -u calgo.py build "$dst"
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py calgo.py pilot "$dst"
date -u
