#!/bin/bash
set -eu
cd "$(dirname "$0")"
date -Is
sacct -X -j "$(awk '{print $2}' jobs.tsv | paste -sd, -)" -o JobID,JobName%18,State,Elapsed,AllocCPUS,NodeList,ExitCode
for stage in audit mentor rank-audit rank-mentor beam cost; do
  echo "$stage $(find "results/$stage" -name '*.json' 2>/dev/null | wc -l)"
done
echo "training stages $(find results/models -name done.json 2>/dev/null | wc -l) / 48"
for f in logs/third-train-*; do if test -f "$f";then tail -1 "$f";fi;done
