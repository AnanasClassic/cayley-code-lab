#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,22p'
export BINDIR=build/poltrain-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized policy.cpp -o "$BINDIR"/policy
sha256sum "$BINDIR"/* policy.cpp family.inc policytrain.py results/poltrain/plan.json
"$py" -u policytrain.py qa
srun --kill-on-bad-exit=1 --cpu-bind=threads -n1 -c20 "$py" -u policytrain.py run
date -u
