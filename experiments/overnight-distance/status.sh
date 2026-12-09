#!/bin/bash
set -eu
cd "$(dirname "$0")"
date -Is
if [ -s jobs.tsv ]; then
 ids=$(awk '{print $2}' jobs.tsv | paste -sd, -)
 sacct -X -j "$ids" -o JobID,JobName,State,Elapsed,AllocCPUS,NodeList,ExitCode
 squeue -j "$ids" -o "%.9i %.16j %.10T %.10M %.28R" || true
fi
python3 report.py --status
