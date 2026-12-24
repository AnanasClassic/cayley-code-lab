#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
py=$HOME/.local/bin/python3.12
date -u;hostname;lscpu|sed -n '1,17p'
dst=build/arc-$SLURM_JOB_ID
mkdir -p "$dst"
export DIRECT_EXE=$dst/direct EXTEND_EXE=$dst/extend
g++ --version | head -1
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized direct.cpp -o "$DIRECT_EXE" &
pid=$!
g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wno-maybe-uninitialized arc.cpp -o "$EXTEND_EXE"
wait "$pid"
sha256sum "$EXTEND_EXE" "$DIRECT_EXE" direct.cpp layer.cpp layers.hpp wide.hpp cover_core.hpp allocation.hpp packing.hpp profile.hpp dual.hpp arc.cpp gate.hpp arc.hpp arcverify.py gate/*.hpp roofprice.hpp roofframe.hpp mergecost.hpp tariff.inc sweep.hpp pairselect.hpp orbit.hpp imageaudit.py edgeplan.hpp arcrun.py arcaudit.py quotient.py twingen.py roofgen.py bands.hpp cycleplan.hpp bandgen.py cycleverify.py cyclegen.py cyclic-histo.hpp
VALIDATE=1 "$py" -c 'import arcaudit as x;x.MODES=["overFull","arc","arcPlain","arcLoose","arcWide","arcMix"];x.quick(30)'
if grep -q 'A-full-' results/"$1"/plan.json;then "$py" -u acmfull.py "$dst";fi
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py arcrun.py "$@"
date -u
