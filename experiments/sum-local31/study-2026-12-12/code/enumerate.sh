#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
app=$1
shift
g++ -std=c++17 -O3 -march=native -Wall -Wextra "$app.cpp" -o "build/$app"
sha256sum "$app.cpp" "build/$app"
if [ "$app" = bridge ]; then
 srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u exact_run.py bridge build/bridge
fi
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u exact_run.py kasai3 "build/$app" "$@"
date -u
