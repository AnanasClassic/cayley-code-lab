#!/bin/bash
set -euo pipefail
mkdir -p logs
cpu=AMD7V12-RTX4500-CCP-common
gpu=AMD7763-A100-CCP-common,AMD9554-H200NVL-common,AMD7V12-RTX4500-CCP-common
submit(){
 local stage="$1"; shift
 local id
 id=$(sbatch --parsable -J "third-$stage" -o 'logs/%x-%A_%a' "$@")
 echo "$stage $id" >>jobs.tsv
 echo "$id"
}
case "$1" in
 mentor)
  submit audit -p "$cpu" -c 6 --mem=12G -t 00:40:00 mentor.sh audit
  submit mentor -p "$cpu" -c 20 --mem=12G -t 01:45:00 mentor.sh mentor ;;
 rank) submit rank -p "$cpu" -c 8 --mem=12G -t 01:15:00 rank.sh ;;
 base) submit base -p "$cpu" -c 6 --mem=18G -t 00:40:00 base.sh ;;
 train)
  train=$(submit train -p "$gpu" --gres=gpu:1 -c 2 --mem=20G -t 02:15:00 --array=0-5%1 gpu.sh)
  submit evaluate -p "$cpu" -c 8 --mem=22G -t 01:00:00 --array=0-5%1 --dependency="aftercorr:$train" --kill-on-invalid-dep=yes eval.sh ;;
 report)
  deps=$(awk '$1!="report"{print $2}' jobs.tsv | paste -sd: -)
  submit report -p "$cpu" -c 1 --mem=6G -t 00:30:00 --dependency="afterany:$deps" report.sh ;;
esac
