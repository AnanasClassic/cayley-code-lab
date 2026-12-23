#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
g++ -std=c++17 -O3 -march=native -Wall -Wextra levels.cpp -o build/levels
sha256sum build/levels levels.cpp tests/*.txt
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u levelrun.py
date -u
