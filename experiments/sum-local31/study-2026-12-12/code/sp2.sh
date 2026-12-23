#!/usr/bin/env bash
set -euo pipefail
g++ -O3 -march=native -std=c++17 -Wall -Wextra impulse.cpp -o build/impulse
sha256sum impulse.cpp build/impulse
VALIDATE=1 ROUNDS=100 build/impulse inputs/spdev007.txt i-4-10-1-24 80711 60 |tail -2
bash sparse.sh sptwo spdev
