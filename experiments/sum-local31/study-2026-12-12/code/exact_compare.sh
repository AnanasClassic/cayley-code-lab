#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=${CODE_PYTHON:-$HOME/.local/bin/python3.12}
mkdir -p build results
date -u
hostname
if [ -f build/kasai.cpp ]; then
 echo "0dd279be2e41cd81ce7d70b767854012bd106116d57fd455dc9262bbb1aa3620  build/kasai.cpp" | sha256sum -c
 g++ -std=c++17 -O3 -march=native -pthread build/kasai.cpp -o build/kasai
fi
srun --kill-on-bad-exit=1 --cpu-bind=cores "$py" -u exact_compare.py "$@"
date -u
