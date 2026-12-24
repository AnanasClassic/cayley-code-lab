#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
sha256sum build/qedist-cli qrpool.py independent.py exact-data/K48.json
"$py" -u qrpool.py restart "$1"
srun --kill-on-bad-exit=1 --cpu-bind=cores -c "$SLURM_CPUS_PER_TASK" "$py" -u qrpool.py run "$@"
date -u
