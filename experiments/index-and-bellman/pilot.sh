#!/bin/bash
set -euo pipefail
bash build.sh
mkdir -p pilot
./experiment inputs/fresh00.txt idx:2:7:2:0 12 1 - 0 > pilot/index.log
./experiment inputs/fresh00.txt collect 12001 0 pilot 2050 > pilot/train.log
./experiment inputs/fresh00.txt net 33 2 pilot/2000.net 0 > pilot/eval.log
tail -2 pilot/*.log 2>/dev/null || true
