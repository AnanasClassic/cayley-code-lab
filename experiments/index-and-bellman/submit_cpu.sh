#!/bin/bash
set -euo pipefail
mkdir -p logs
submit(){
 local stage=$1 cpus=$2 wall=$3 dep=${4:-}
 local args=()
 if [[ -n "$dep" ]]; then args+=(--dependency="afterany:$dep"); fi
 local id
 id=$(sbatch --parsable -p AMD7V12-RTX4500-CCP-common -J "second-$stage" -c "$cpus" --mem="$((2*cpus+1))G" -t "$wall" -o logs/%x-%j "${args[@]}" cpu.sh "$stage")
 echo "$stage $id" >>jobs.tsv
 echo "$id"
}
train=$(submit train 8 01:45:00)
submit collect 8 00:15:00
submit projection 24 02:00:00
submit cpu 12 00:35:00 "$train"
submit cost 12 02:30:00 "$train"
