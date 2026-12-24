#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
"$py" -u qpanel.py "$1" materialize &
pids=($!)
buildmath &
pids+=($!)
for solver in geosearch wide modelwide impulse temper historywide;do
 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized -Wno-uninitialized -o "$BINDIR"/"$solver" "$solver".cpp &
 pids+=($!)
done
for pid in "${pids[@]}";do wait "$pid";done
sha256sum "$BINDIR"/{geosearch,modelwide,wide,rw,historywide,temper,impulse} "$1".json results/"$1"/plan.json qenv.sh qwarm.py qpanel.py qecmethods.py
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py compareall.py "$1" "${2:-run}"
date -u
