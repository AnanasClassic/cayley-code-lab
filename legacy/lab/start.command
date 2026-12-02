#!/bin/bash
set -e
cd -- "$(dirname -- "$0")"
if [[ -n "${CAYLEY_PYTHON:-}" ]]; then
  python="$CAYLEY_PYTHON"
elif [[ -x .venv/bin/python ]]; then
  python=.venv/bin/python
else
  python=python3
fi
exec "$python" app.py
