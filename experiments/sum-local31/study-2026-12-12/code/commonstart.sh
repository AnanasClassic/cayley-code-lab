set -eu
cd "$HOME/common-v1"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 STUDY_QDIST_BACKEND=core PYTHONNOUSERSITE=1
sha256sum --quiet -c docs/COMMON48.sha256
sha256sum --quiet -c binary.sha
sha256sum --quiet -c common.sha
exec env/bin/python -u commonqueue.py
