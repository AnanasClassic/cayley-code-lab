#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 STUDY_QDIST_BACKEND=core
export PYTHONPATH="${QEC_PACKS:-$PWD/build/qec/release-P3XdoRBd/q-linux}:${QEC_EXTRAS:-$PWD/build/qec/release-P3XdoRBd/q-extra}:${QDEPS:-$HOME/minweight-study-20261210/build/core-deps}"
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
date -u;hostname;lscpu|sed -n '1,17p'
export BINDIR=$(mktemp -d "$PWD/build/$1-$SLURM_JOB_ID-XXXXXXXX")
export CW_PLACE=$(mktemp -d "$PWD/logs/placement-$SLURM_JOB_ID-XXXXXXXX")
export NUMBA_CACHE_DIR="$BINDIR/numba"
export MPLCONFIGDIR="$BINDIR/mpl"
mkdir -p "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR"
sha256sum "${PYTHONPATH%%:*}"/{sisyphus_qec/{chain_compact,search}.py,codedistance/distance.py} qecmethods.py
g++ --version|head -1
buildmath(){
    mkdir -p "$BINDIR"/source
    cp instrument.py build_rw.sh "$BINDIR/"
    cp source/dist.tar source/m4ri.tgz "$BINDIR/source"
    bash "$BINDIR/build_rw.sh" >"$BINDIR/rw-build.log" 2>&1 || { tail -32 "$BINDIR/rw-build.log";return 1; }
    cp "$BINDIR/build/rw" "$BINDIR/rw"
    sha256sum "$BINDIR/rw"
}
