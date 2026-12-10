#!/bin/bash
set -euo pipefail
source env.sh
"$py" -Bu test_graph.py
"$py" -Bu exact_bridge.py
"$py" -Bu evaluate.py base
