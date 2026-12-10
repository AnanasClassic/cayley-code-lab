#!/bin/bash
set -euo pipefail
source env.sh
"$py" -Bu learn.py "${SLURM_ARRAY_TASK_ID:-0}"
