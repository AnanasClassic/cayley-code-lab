#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
mkdir -p build results
date -u
hostname
g++ -std=c++17 -O3 -march=native -Wall -Wextra cycles.cpp -o build/cycles
sha256sum cycles.cpp build/cycles
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u exact_run.py "$@"
date -u
