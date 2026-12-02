#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
"$py" prepare.py
"$py" report.py
if [ "${1:-}" = "--fresh" ]; then
    cxx=${CXX:-clang++}
    "$cxx" -O3 -std=c++20 -mcpu=native native/search.cpp -o native/search
    "$cxx" -O3 -std=c++20 -mcpu=native native/diagnose.cpp -o native/diagnose
    "$py" make_starts.py
    native/search starts-native.txt > results/native.txt
    "$py" make_starts.py --followup
    native/search starts-followup.txt followup > results/followup_native.txt
    native/diagnose starts-followup.txt > results/upperbounds.txt
    "$cxx" -O3 -std=c++20 -mcpu=native -shared -fPIC cayley/projection.cpp -o cayley/projection.so
    "$py" cayley/experiment.py train
    "$py" cayley/experiment.py test
    "$py" cayley/experiment.py followup
    "$py" cayley/beam_policy.py
    "$py" cayley/beam_policy.py --replicate
    "$py" cayley/diversity.py
    "$py" cayley/mixed_ablation.py
    "$py" report.py
fi
