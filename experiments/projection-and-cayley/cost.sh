#!/bin/bash
set -eu
python3 -u cost.py "$SLURM_ARRAY_TASK_ID"
