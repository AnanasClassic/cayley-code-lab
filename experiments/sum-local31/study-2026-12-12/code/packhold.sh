#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=$(mktemp -d "$PWD/build/$1-$SLURM_JOB_ID-XXXXXXXX")
g++ --version|head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -o "$BINDIR"/packmeet packmeet.cpp
sha256sum "$BINDIR"/packmeet packmeet.cpp "$1".json results/"$1"/plan.json
"$py" -u packcheck.py "$BINDIR"/packmeet >"$BINDIR"/self.log
cat "$BINDIR"/self.log
cmp "$BINDIR"/self.log logs/packcheck.log
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py packholdrun.py "$1"
date -u
