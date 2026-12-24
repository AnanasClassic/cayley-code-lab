#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
date -u
hostname
g++ -std=c++17 -O3 -march=native -Wall -Wextra "$2.cpp" -o "build/$2"
sha256sum "$2.cpp" "build/$2"
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u probe.py "$1" "build/$2"
date -u
