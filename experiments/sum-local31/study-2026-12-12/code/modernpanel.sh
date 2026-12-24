#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
export py
cp build/qedist-cli "$BINDIR"/
cp -R external-c/tropidist "$BINDIR"/
export TROPIDIST="$BINDIR/tropidist"
export PYTHONPATH="$TROPIDIST:$PYTHONPATH"
bash buildqsf.sh &
pids=($!)
if test "$1" != modernqa;then
 for f in geosearch chainmeet;do
  g++ -std=c++17 -O3 -march=native -o "$BINDIR/$f" "$f.cpp" &
  pids+=($!)
 done
fi
"$py" -c 'from cdist import kernel,sparse_dp,search;print(kernel.lib(),sparse_dp.build_lib(),search.lib(),search.lib().gm_num_threads());assert search.lib().gm_num_threads()==1' &
pids+=($!)
for pid in "${pids[@]}";do wait "$pid";done
sha256sum "$BINDIR"/{qedist-cli,qsf} "$TROPIDIST"/cdist/*.so modern.py qsf.cpp qenv.sh
if test "$1" = modernqa;then
 srun --cpu-bind=threads --kill-on-bad-exit=1 "$py" -u bindrun.py moderntest.py
else
 sha256sum "$BINDIR"/{geosearch,chainmeet}
 srun --cpu-bind=threads --kill-on-bad-exit=1 "$py" -u bindrun.py modernbench.py "$1"
fi
date -u
