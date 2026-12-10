#!/bin/bash
set -euo pipefail
dependencies=$(awk '$1!="report"{print $2}' jobs.tsv | paste -sd: -)
id=$(sbatch --parsable -J second-report -p AMD7V12-RTX4500-CCP-common -c 1 --mem=4G -t 00:20:00 --dependency="afterany:$dependencies" -o logs/%x-%j finish.sh)
echo "report $id" >>jobs.tsv
