#!/usr/bin/env bash
set -euo pipefail
S=external-c/Qubitserf/cpp
"${CXX:-g++}" -std=c++17 -DNDEBUG -O3 -march=native -pthread -I"$S" -o "${BINDIR:-build}/qsf" qsf.cpp "$S"/distfind/{bz,mitm,cc,css}.cpp "$S"/qsf/{gf2,backend_cpu}.cpp
