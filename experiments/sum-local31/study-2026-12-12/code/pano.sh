#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="${QDEPS:-$HOME/minweight-study-20261210/build/core-deps}"
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
export STUDY_QDIST_BACKEND=core PYTHONDONTWRITEBYTECODE=1
date -u
hostname
lscpu |sed -n '1,17p'
export BINDIR=build/$1-$SLURM_JOB_ID
mkdir -p "$BINDIR"
"$py" -u panorun.py prepare "$1" &
pids=($!)
for x in wide unified lanes impulse temper mixbig main; do
  dst=$x
  if [ "$x" = main ]; then dst=search; fi
  g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized "$x".cpp -o "$BINDIR"/"$dst" &
  pids+=($!)
done
for pid in "${pids[@]}";do wait "$pid";done
sha256sum "$BINDIR"/* build/rw unified.cpp reveal.hpp network.inc lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp qdist_core.py
if [ "$2" = check ];then
  VALIDATE=1 srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py panorun.py "$1" check
fi
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py panorun.py "$1"
date -u
