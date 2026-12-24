#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
export BINDIR=build/$1
shift
mkdir -p "$BINDIR"
for x in wide reservoir lanes; do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$x".cpp -o "$BINDIR"/"$x"
done
sha256sum "$BINDIR"/{reservoir,wide,lanes} lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp
for m in l-0-3-20-4-100-50-64-0 l-1-4-35-4-100-50-96-1 l-0-4-47-4-100-50-128-0; do
 for h in mixdev015 spdev001 val003; do
   VALIDATE=1 "$BINDIR"/lanes inputs/"$h".txt "$m" 4818 .11 |tail -2
 done
done
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py generun.py "$@"
date -u
