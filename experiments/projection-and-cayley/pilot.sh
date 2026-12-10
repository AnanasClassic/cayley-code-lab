#!/bin/bash
set -euo pipefail
source env.sh
export OUT=pilot-graph PILOT=1
bash gpu.sh
"$py" -Bu evaluate.py 0
