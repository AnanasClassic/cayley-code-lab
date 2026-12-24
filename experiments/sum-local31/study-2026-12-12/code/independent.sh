#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
sha256sum build/qedist-cli independent.py exact-data/K48.json
for cap in "$@"; do
  srun -N1 -n1 -c "$SLURM_CPUS_PER_TASK" --cpu-bind=cores "$py" -u independent.py "independent" K48 "$cap" "$SLURM_CPUS_PER_TASK"
done
date -u
