#!/bin/bash
set -euo pipefail
source env.sh
mkdir -p rankers
g++ -std=c++17 -O3 -march=x86-64-v3 -I src/third -DLEARNED_SELECTION projection.cpp -o ranked
./ranked test
./ranked generate 2048 > rankers/examples.tmp
mv rankers/examples.tmp rankers/examples.txt
"$py" -Bu fit_rank.py
python3 -u mentor.py rank-audit
python3 -u mentor.py rank-mentor
