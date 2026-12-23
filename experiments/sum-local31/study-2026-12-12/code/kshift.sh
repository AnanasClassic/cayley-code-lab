#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u
hostname
lscpu |sed -n '1,17p'
export KEXE=build/kshift-"$SLURM_JOB_ID" TIES=46
export KMETHODS="pa-50-0-1-96-1-12-2048-0,pa-60-0-1-128-1-12-2048-0,pa-75-0-1-144-1-12-2048-0,pa-90-0-1-224-1-12-2048-0"
g++ -std=c++17 -O3 -march=native pivotal.cpp -o "$KEXE"
sha256sum "$KEXE" pivotal.cpp wide.cpp wide.hpp
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u wide_runs.py "$@"
date -u
