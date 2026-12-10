#!/bin/bash
set -euo pipefail
cpu=AMD7V12-RTX4500-CCP-common
train=$(awk '$1=="train"{print $2}' jobs.tsv | tail -1)
report=$(awk '$1=="report"{print $2}' jobs.tsv | tail -1)
id=$(sbatch --parsable -J third-cost -p "$cpu" -c 6 --mem=6G -t 00:45:00 --array=0-5%1 --dependency="aftercorr:$train" --kill-on-invalid-dep=yes -o logs/%x-%A_%a cost.sh)
echo "cost $id" >>jobs.tsv
summary=$(sbatch --parsable -J third-cost-report -p "$cpu" -c 1 --mem=3G -t 00:15:00 --dependency="afterany:$report:$id" -o logs/%x-%j cost_report.sh)
echo "cost-report $summary" >>jobs.tsv
