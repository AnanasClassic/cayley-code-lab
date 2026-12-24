#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u; hostname
lscpu |sed -n '1,17p'
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized irrexact.cpp -o build/irrexact
sha256sum build/{irrexact,qedist-cli} irrexact.cpp standards.py irrbench.py
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u standards.py stdzen
date -u
