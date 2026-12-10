#!/bin/bash
set -eu
python3 report.py
python3 - <<'PY'
from run import *
missing=[]
for stage in ['projection','collect','train','cpu','gpu','cost']:
    try:
        for task in set(jobs(stage,range(len(TRAIN)))):
            s,n,seed=task[:3]
            folder=directory(s,n,seed) if s in ('train','collect') else OUT/s/key(task)
            if not (folder/'result.json').is_file():missing.append(task)
    except Exception as exc:missing.append([stage,str(exc)])
save(OUT/'report'/'missing-all.json',missing)
if missing:raise SystemExit(f'{len(missing)} missing tasks or incomplete stages')
print('All expected runs present')
PY
