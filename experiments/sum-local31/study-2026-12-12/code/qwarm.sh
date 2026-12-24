#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
buildmath &
p=$!
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py qwarm.py full
wait "$p"
date -u
