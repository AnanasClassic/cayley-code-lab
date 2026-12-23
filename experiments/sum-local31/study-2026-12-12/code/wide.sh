#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
date -u
hostname
if [ "${COMPILE:-1}" = 1 ]; then
 "$py" gen_wide.py
 g++ -std=c++17 -O3 -march=native wide.cpp -o build/wide
 sha256sum wide.cpp wide.hpp build/wide
fi
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u wide_runs.py "$@"
date -u
