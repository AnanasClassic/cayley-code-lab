#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
g++ -std=c++17 -O3 -march=native -Wall -Wextra allwords.cpp -o build/allwords
sha256sum allwords.cpp build/allwords recount.py
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u recount.py run
date -u
