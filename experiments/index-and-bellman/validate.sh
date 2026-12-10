#!/bin/bash
set -euo pipefail
g++ -std=c++17 -march=x86-64-v3 -O3 validate.cpp -o validate
base="$HOME/benchmarks/cube666-20260909"
export PYTHONPATH="$HOME/training/cube444-blocks-20261023/deps:$base/venv/lib/python3.12/site-packages"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$base/python/cpython-3.12-linux-x86_64-gnu/bin/python3.12" -Bu validate.py
