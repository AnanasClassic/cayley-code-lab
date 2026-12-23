#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
dst=build/pbench-$SLURM_JOB_ID
mkdir -p "$dst" tables
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized projtest.cpp -o "$dst"/projtest
sha256sum "$dst"/projtest projected.hpp pbench.py ptest.py
"$py" -c "from ptest import tests;tests(120,'$dst/projtest')"
for q in quick model large;do
 "$py" -u pbench.py "tables/pt-$SLURM_JOB_ID-$q.csv" "$dst"/projtest "$q"
done
date -u
