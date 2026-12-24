#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized mixed.cpp -o build/mixed
sha256sum build/{pivotal,mixed,impulse,wide} mixed.cpp wide.cpp wide.hpp
for m in ma-75-100-100-128-1-12-2048-0 md-90-100-150-224-1-10-2048-2 ma-75-0-0-128-1-12-2048-1; do
 VALIDATE=1 build/mixed inputs/mixdev015.txt "$m" 4818 .20 |tail -2
done
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u mixedrun.py "$@"
date -u
