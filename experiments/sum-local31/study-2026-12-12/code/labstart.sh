set -eu
cd "$HOME/bench-v1"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 STUDY_QDIST_BACKEND=core PYTHONNOUSERSITE=1
sha256sum --quiet -c docs/WEB171.sha256
sha256sum --quiet -c binary.sha
sha256sum --quiet -c scale.sha
exec env/bin/python -u labqueue.py
