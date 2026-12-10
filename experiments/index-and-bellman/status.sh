#!/bin/bash
set -eu
cd "$(dirname "$0")"
date -Is
ids=$(awk '{print $2}' jobs.tsv | paste -sd, -)
sacct -X -j "$ids" -o JobID,JobName%20,State,Elapsed,AllocCPUS,NodeList,ExitCode
for s in projection collect train eval-cpu eval-gpu cost; do
  count=$(find "results/$s" -name result.json 2>/dev/null | wc -l)
  echo "$s $count"
done
echo "GPU models completed $(find results/gpu -name done.json 2>/dev/null | wc -l) / 16"
for f in logs/second-fit-* logs/second-projection-*; do
  if test -f "$f"; then tail -1 "$f"; fi
done
