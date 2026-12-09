#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
partition=AMD7V12-RTX4500-CCP-common
submit(){
 local stage=$1 cpus=$2 wall=$3 dep=${4:-}
 local args=()
 if [[ -n "$dep" ]];then args+=(--dependency="afterany:$dep");fi
 local id
 id=$(sbatch --parsable -J "codes-$stage" -p "$partition" --nodes=1 --ntasks=1 -c "$cpus" --mem="$((2*cpus+2))G" -t "$wall" -o 'logs/%x-%j.log' "${args[@]}" stage.sh "$stage")
 id=${id%%;*}
 echo "$stage $id" >>jobs.tsv
 echo "$id"
}
a=$(submit A 6 00:25:00)
b=$(submit B 24 00:30:00)
aux=$(submit aux 2 00:25:00)
c=$(submit C 32 01:45:00 "$a:$b:$aux")
d=$(submit DEF 32 04:15:00 "$c")
g=$(submit G 32 02:00:00 "$d")
submit report 1 00:25:00 "$g"
cat jobs.tsv
