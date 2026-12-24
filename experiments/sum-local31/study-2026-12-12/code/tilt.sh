#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
g++ -std=c++17 -O3 -march=native -Wall -Wextra bias.cpp -o build/bias
g++ -std=c++17 -O3 -march=native -DDIAGNOSTIC bias.cpp -o build/diagnostic
sha256sum bias.cpp wide.cpp wide.hpp build/bias build/diagnostic
VALIDATE=1 ROUNDS=600 build/bias qc/K48.txt bd-100-2-6-14-11-46-2048 841345 120 | tail -2
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u tilt.py run
date -u
