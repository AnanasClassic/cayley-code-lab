#!/usr/bin/env bash
set -euo pipefail
py=$HOME/.local/bin/python3.12
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized expert.cpp -o build/expert
g++ -std=c++17 -O3 -march=native -DSCALAR expert.cpp -o build/expert_scalar
sha256sum expert.cpp build/expert build/expert_scalar
"$py" vetexpert.py
bash queue.sh "$@"
