#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
export PYTHONPATH="$PWD/upstream${PYTHONPATH:+:$PYTHONPATH}"
"$py" checksums.py
"$py" prepare.py
"${CXX:-clang++}" -std=c++20 -O3 -march=native -shared -fPIC features.cpp -o features.so
"$py" verify_features.py
if [ "${1:-}" = "--fresh" ]; then
    "$py" examples.py
    "$py" fit.py
    "$py" experiment.py validation
    "$py" experiment.py test
    "$py" confirmation.py
    "$py" confirmation.py --controls
    "$py" solve.py --confirm
fi
"$py" report.py
"$py" report_forms.py
"$py" root_check.py
"$py" report_guard.py
"$py" report_direct.py
