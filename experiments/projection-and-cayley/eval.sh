#!/bin/bash
set -euo pipefail
source env.sh
"$py" -Bu evaluate.py "${1:-$SLURM_ARRAY_TASK_ID}"
