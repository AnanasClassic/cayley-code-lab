#!/usr/bin/env bash
set -euo pipefail
dst=build/adj-$SLURM_JOB_ID
date -u;hostname
mkdir -p "$dst"
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized spectrum.cpp -o "$dst"/spectrum &
pid=$!
g++ -std=c++17 -O3 -march=native -Wall -Wextra gapseries.cpp -o "$dst"/gapseries
wait "$pid"
sha256sum "$dst"/* spectrum.cpp gapseries.cpp adjrun.py inputs/kumar*.series
srun --kill-on-bad-exit=1 --cpu-bind=threads "$HOME"/.local/bin/python3.12 -u onecore.py adjrun.py "$dst"
date -u
