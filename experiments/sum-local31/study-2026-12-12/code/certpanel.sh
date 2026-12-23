#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
export py
export PYTHONPATH="$PWD"/build/qec/ortools915/q-ort:$PYTHONPATH
bash buildpublished.sh &
pids=($!)
buildmath &
pids+=($!)
for f in geosearch chainmeet;do
 g++ -std=c++17 -O3 -march=native -o "$BINDIR/$f" "$f.cpp" &
 pids+=($!)
done
for pid in "${pids[@]}";do wait "$pid";done
sha256sum "$BINDIR"/{sat,bz,bzvec,mw,mwor,geosearch,chainmeet,rw} certpanel.sh certarena.py qenv.sh genmatrix.py
if test "$1" = certqa;then
 srun --cpu-bind=threads --kill-on-bad-exit=1 "$py" -u bindrun.py certtests.py
else
 srun --cpu-bind=threads --kill-on-bad-exit=1 "$py" -u bindrun.py certbench.py "$1"
fi
date -u

