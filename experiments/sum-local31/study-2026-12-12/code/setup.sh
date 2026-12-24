#!/usr/bin/env bash
set -euo pipefail
mkdir -p build logs results
date -u
hostname
head -26 /proc/cpuinfo
g++ --version
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH="${QDEPS:-$HOME/minweight-study-20261210/build/core-deps}"
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
export STUDY_QDIST_BACKEND=core
"$py" -c 'import numpy,numba,qdist;from pathlib import Path; print(numpy.__version__,numba.__version__);qdist.equivalence(Path("inputs/small001.txt"))'
bash build.old
STUDY_ARCH=-march=native bash build_rw.sh
ldd build/rw
sha256sum build/{historical,rw,search}
