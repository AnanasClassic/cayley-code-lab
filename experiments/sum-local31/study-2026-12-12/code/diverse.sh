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
g++ --version|head -1
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u diversemake.py "$1"
"$py" -u divrun.py "$1" materialize &
pids=($!)
for x in general modelwide wide impulse temper main; do
  dst=$x
  if [ "$x" = main ]; then dst=search; fi
  g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized "$x".cpp -o "$BINDIR"/"$dst" &
  pids+=($!)
done
for pid in "${pids[@]}";do wait "$pid";done
sha256sum "$BINDIR"/* build/rw general.cpp modelwide.cpp wide.hpp qdist_core.py divrun.py divpanel.py "$1".json results/"$1"/plan.json
if [ "${2:-run}" = check ];then
  VALIDATE=1 srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py divrun.py "$1" qa
else
  srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py divrun.py "$1"
fi
date -u
