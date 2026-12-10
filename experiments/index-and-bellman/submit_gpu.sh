#!/bin/bash
set -euo pipefail
part=AMD7763-A100-CCP-common,AMD9554-H200NVL-common,AMD7V12-RTX4500-CCP-common
previous=$(awk '$1=="collect"{print $2}' jobs.tsv | tail -1)
for first in 0 4; do
 indices=("$first" "$((first+1))" "$((first+2))" "$((first+3))")
 id=$(sbatch --parsable -J second-fit -p "$part" --gres=gpu:1 -c 2 --mem=12G -t 01:45:00 --dependency="afterany:$previous" -o logs/%x-%j gpu.sh "${indices[@]}")
 echo "fit$first $id" >>jobs.tsv
 previous=$id
 eval_id=$(sbatch --parsable -J second-frozen -p AMD7V12-RTX4500-CCP-common -c 12 --mem=20G -t 00:45:00 --dependency="afterany:$id" -o logs/%x-%j cpu.sh gpu "${indices[@]}")
 echo "frozen$first $eval_id" >>jobs.tsv
done
cat jobs.tsv
