#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/sweeptest-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$@" sweep.cpp; }
compile -o "$BINDIR"/jf_native & pm=$!
compile -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/jf_scalar
wait "$pm"
sha256sum "$BINDIR"/* sweep.cpp joinimpl.hpp sweeptest.py sweepplan.py sweep.hpp
"$py" -u sweeptest.py test "$BINDIR"/jf_native 80
"$py" -u sweeptest.py test "$BINDIR"/jf_scalar 80
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py sweeptest.py run
date -u
