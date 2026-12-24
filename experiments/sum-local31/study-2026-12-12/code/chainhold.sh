#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=$(mktemp -d "$PWD/build/$1-$SLURM_JOB_ID-XXXXXXXX")
g++ --version|head -1
for prog in capmeet chainmeet;do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -o "$BINDIR"/"$prog" "$prog".cpp
done
sha256sum "$BINDIR"/capmeet "$BINDIR"/chainmeet capmeet.cpp chainmeet.cpp "$1".json results/"$1"/plan.json
"$py" -u chaincheck.py "$BINDIR"/chainmeet >"$BINDIR"/self.log
cat "$BINDIR"/self.log
cmp "$BINDIR"/self.log logs/chaincheck2.log
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py chainholdrun.py "$1"
date -u
