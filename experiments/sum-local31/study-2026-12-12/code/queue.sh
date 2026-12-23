#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="${QDEPS:-$HOME/minweight-study-20261210/build/core-deps}"
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
export STUDY_QDIST_BACKEND=core PYTHONDONTWRITEBYTECODE=1
date -u
hostname
lscpu | head -24 || true
if [ "${COMPILE:-0}" == 1 ]; then
 bash build.sh
 "$py" -u validate.py
fi
for name in "$@"; do
 mkdir -p results/"$name"
 srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u launch.py "$name"
done
date -u
