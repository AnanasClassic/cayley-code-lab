#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
base=../overnight-distance
archive=../../artifacts/QR200-CayleyPy-Pilgrim.zip
mkdir -p src/third src/overnight-distance logs inputs
cp "$base"/inputs/* inputs/
cp "$base"/{meta.json,rw} .
cp "$base"/{solver.cpp,model.hpp} src/overnight-distance/
cp ../pilgrim/cayleypy_pilgrim_model.py .
unzip -oq "$archive" 'upstream/*'
unzip -p "$archive" pilgrim.pt > historical.pt
echo '36dea0d0866b83cf22b4cf3e9a64999abaa863530273cfdef3cf1166affd38f5  historical.pt' | sha256sum -c -
bash build.sh
g++ -std=c++17 -O3 -march=x86-64-v3 -I src/third projection.cpp -o projection
./projection test
python3 mentor.py prepare
source env.sh
"$py" test_graph.py
"$py" exact_bridge.py
