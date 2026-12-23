#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/joinprice-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized joinprice.cpp -o "$BINDIR"/price
sha256sum "$BINDIR"/* joinprice.cpp joinimpl.hpp joinprice.py results/joinprice/probes sweep.hpp
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py joinprice.py run
date -u
