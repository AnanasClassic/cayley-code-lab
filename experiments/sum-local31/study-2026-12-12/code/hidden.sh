#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
g++ -std=c++17 -O3 -march=native -Wall -Wextra recover.cpp -o build/recover
sha256sum build/{wide,tilted,recover} hiddenrun.py hidden.json results/hidden/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u hiddenrun.py
date -u
