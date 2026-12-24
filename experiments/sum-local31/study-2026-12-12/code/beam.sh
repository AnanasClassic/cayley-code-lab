#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized pathbeam.cpp -o build/pathbeam
sha256sum build/{pathbeam,wide,impulse,tilted} net.inc pathbeam.cpp
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u beameval.py bsp beamcases
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u beameval.py bdense beamcases
date -u
