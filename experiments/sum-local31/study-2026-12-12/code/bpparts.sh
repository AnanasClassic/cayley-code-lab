#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
sha256sum --quiet -c docs/BPPARTS.sha256
"$py" -c 'import qecaudit as q; q.ready()'
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py bpparts.py
date -u
