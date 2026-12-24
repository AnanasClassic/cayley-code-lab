#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
export py
sha256sum --quiet -c docs/SMALLPROOF.sha256
cp build/qedist-cli "$BINDIR"/
cp -R external-c/tropidist "$BINDIR"/
export TROPIDIST="$BINDIR/tropidist"
export PYTHONPATH="$TROPIDIST:$PWD/build/qec/ortools915/q-ort:$PYTHONPATH"
bash buildqsf.sh &
pids=($!)
buildmath &
pids+=($!)
for f in geosearch chainmeet smalltruth;do
 g++ -std=c++17 -O3 -march=native -o "$BINDIR/$f" "$f.cpp" &
 pids+=($!)
done
"$py" -c 'from cdist import kernel,sparse_dp,search;print(kernel.lib(),sparse_dp.build_lib(),search.lib(),search.lib().gm_num_threads());assert search.lib().gm_num_threads()==1' &
pids+=($!)
for pid in "${pids[@]}";do wait "$pid";done
bash buildpublished.sh
sha256sum "$BINDIR"/{sat,bz,bzvec,mw,mwor,geosearch,chainmeet,rw,qedist-cli,qsf,smalltruth} "$TROPIDIST"/cdist/*.so
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py smallproof.py "$1"
date -u
export CW_PLACE=$(mktemp -d "$PWD/logs/reference-$SLURM_JOB_ID-XXXXXXXX")
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py smalltruth.py "$BINDIR/smalltruth"
date -u
