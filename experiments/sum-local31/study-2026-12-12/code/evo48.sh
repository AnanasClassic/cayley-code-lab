#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py="$HOME/.local/bin/python3.12"
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=$(mktemp -d "$PWD/build/$1-$SLURM_JOB_ID-XXXXXXXX")
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
g++ --version|head -1
sha256sum --quiet -c docs/EVO48.sha256
for solver in geosearch permevo;do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized -o "$BINDIR"/"$solver" "$solver".cpp &
 if [[ $solver == geosearch ]];then p=$!;else q=$!;fi
done
wait "$p"
wait "$q"
sha256sum "$BINDIR"/{geosearch,permevo} "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py evo48run.py 
date -u
