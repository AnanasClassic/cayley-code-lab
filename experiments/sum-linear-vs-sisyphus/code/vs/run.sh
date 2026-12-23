#!/bin/sh
set -eu
cd "$(dirname "$0")"
export NUMBA_CACHE_DIR="$PWD/cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p cache
sh build.sh
python3 -B compare.py
python3 -B warmcheck.py
python3 -B analyze.py
python3 -B report.py
