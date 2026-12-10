#!/bin/bash
set -euo pipefail
if [[ $1 == pilot ]]; then
 g++ -O3 -march=x86-64-v3 -std=c++17 -I src/third projection.cpp -o projection
 ./projection test
 python3 mentor.py prepare
 OUT=pilot python3 - <<'PY'
from mentor import *
for stage in ['audit','mentor']:
 (OUT/stage).mkdir(exist_ok=True)
 for p in range(2,7):
  task=[stage,'CT_25' if stage=='audit' else 'fresh00','soft',p,7,4,17100,0 if stage=='audit' else 1,8 if stage=='audit' else 16]
  run(task)
  z=json.loads((OUT/stage/(key(task)+'.json')).read_text())
  print(task,z['best'],z['counts'])
(OUT/'mentor').mkdir(exist_ok=True)
run(['mentor','fresh00','rwAuto',2,0,0,17100,1,16])
PY
else
 python3 -u mentor.py "$1"
fi
