#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/upstream${PYTHONPATH:+:$PYTHONPATH}"
py=${PYTHON:-python3}
"$py" verify_release.py
"$py" prepare.py
if [ "${1:-}" = "--fresh" ]; then
    "$py" train.py
    "$py" bench.py
    "$py" ties.py
fi
"$py" analyze.py
"$py" summarize_ties.py
"$py" trace.py
