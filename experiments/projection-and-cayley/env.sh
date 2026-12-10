base="$HOME/benchmarks/cube666-20260909"
export PYTHONPATH="$PWD/upstream:$PWD/deps:$HOME/training/cube444-blocks-20261023/deps:$base/venv/lib/python3.12/site-packages"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py="$base/python/cpython-3.12-linux-x86_64-gnu/bin/python3.12"
