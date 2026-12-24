#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
g++ --version|head -1
compile(){ g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$@" mergetest.cpp; }
compile -o "$BINDIR"/jf_native & pm=$!
compile -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/jf_scalar
wait "$pm"
sha256sum "$BINDIR"/* mergetest.cpp joinimpl.hpp mergetest.py sweepplan.py sweep.hpp mergecost.hpp tariff.inc pairselect.hpp
"$py" -u mergetest.py test "$BINDIR"/jf_native 80
"$py" -u mergetest.py test "$BINDIR"/jf_scalar 80
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py mergetest.py run "$1"
date -u
