#!/usr/bin/env bash
set -euo pipefail
mkdir -p build
cxx=${CXX:-c++}
arch=${ARCH:--march=native}
bash build.old
"$cxx" -std=c++17 -O3 "$arch" -Wall -Wextra -Wno-maybe-uninitialized sweep.cpp -o build/sweep
"$cxx" -std=c++17 -O3 "$arch" -DSCALAR sweep.cpp -o build/scalar
if [ -e expert.cpp ]; then "$cxx" -std=c++17 -O3 "$arch" -Wall -Wextra -Wno-maybe-uninitialized expert.cpp -o build/expert; fi
