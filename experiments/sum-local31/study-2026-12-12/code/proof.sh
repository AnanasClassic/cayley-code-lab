#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
g++ --version
lscpu | sed -n '1,19p'
mkdir -p build
g++ -std=c++17 -O3 -march=native -Wall -Wextra "$2.cpp" -o "build/$1"
sha256sum "$2.cpp" "build/$1" "qc/$3.txt" proof.py
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u proof.py "$@"
date -u
