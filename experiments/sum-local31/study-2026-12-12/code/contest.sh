#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u; hostname
lscpu |sed -n '1,17p'
sha256sum build/{wide,impulse,temper,mixbig,rw} contest_run.py portfolio.py
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u contest_run.py "$@"
date -u
