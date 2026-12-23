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
for x in wide unified; do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$x".cpp -o "$BINDIR"/"$x"
done
sha256sum "$BINDIR"/{wide,unified} unified.cpp lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp
for m in u-1-2-50-0-4-0-128-1-3-0 u-1-3-50-16-4-0-128-0-3-0; do
 for h in mixdev015 spdev001 val003 uniadd00003; do
   VALIDATE=1 "$BINDIR"/unified inputs/"$h".txt "$m" 4818 .11 |tail -2
 done
done
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py generun.py "$@"
date -u
