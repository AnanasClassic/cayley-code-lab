#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
exec 7>>queue.lock
flock -n 7 || { echo "already queued"; exit 19; }
trap 'code=$?; echo "$(date -Is) exit $code"' EXIT
echo "$(date -Is) waiting for dense and largedense PID $$"
exec 8<../night15/continue.lock
flock -x 8
echo "$(date -Is) predecessor released lock"
sha256sum --check SHA256SUMS
g++ --version | head -n1
g++ -std=c++17 -O3 -march=native local31.cpp -o local31.tmp
mv local31.tmp local31
python3 -I -B -u run.py start
