#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
for x in temper mixbig; do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$x".cpp -o build/"$x"
done
sha256sum build/{temper,mixbig,impulse,wide} mixbig.cpp temper.cpp wide.cpp wide.hpp
for m in xa-0-0-4-128-1-12-2048-0 xd-35-70-4-72-3-10-2048-0; do
 VALIDATE=1 build/temper inputs/mixdev015.txt "$m" 4818 .24 |tail -2
done
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u temperrun.py "$@"
date -u
