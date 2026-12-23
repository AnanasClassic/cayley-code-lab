#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u; hostname
lscpu |sed -n '1,17p'
sha256sum build/qedist-cli ccbound.py exact-data/ext042.json inputs/ext042.txt
srun --kill-on-bad-exit=1 --cpu-bind=cores -c "$SLURM_CPUS_PER_TASK" "$py" -u ccbound.py "$@"
date -u
