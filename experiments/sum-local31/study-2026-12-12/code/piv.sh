#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized pivotal.cpp -o build/pivotal
sha256sum build/{pivotal,tilted,impulse,wide} pivotal.cpp wide.cpp wide.hpp
for m in pa-75-0-1-72-3-12-2048-0 pd-75-4-6-16-5-10-2048-0 pa-75-1-6-24-9-13-2048-0; do
 VALIDATE=1 build/pivotal inputs/spdev005.txt "$m" 4818 .20 |tail -2
done
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u spnewrun.py "$@"
date -u
