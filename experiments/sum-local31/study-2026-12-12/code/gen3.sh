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
for x in wide reservoir; do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$x".cpp -o "$BINDIR"/"$x"
done
sha256sum "$BINDIR"/{reservoir,wide} reservoir.cpp temper.cpp wide.cpp wide.hpp
for m in g-1-3-14-4-50-1-100-50-0 g-0-4-12-4-50-1-100-50-0 g-1-5-13-4-25-3-100-45-0; do
 for h in mixdev015 spdev001 val003; do
   VALIDATE=1 "$BINDIR"/reservoir inputs/"$h".txt "$m" 4818 .11 |tail -2
 done
done
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py generun.py "$@"
date -u
