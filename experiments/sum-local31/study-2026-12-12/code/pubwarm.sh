#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
export PYTHONPATH="$PWD"/build/qec/ortools915/q-ort:$PYTHONPATH
export py
echo "$BINDIR"
bash buildpublished.sh &
p=$!
"$py" - <<'PY'
from ortools.linear_solver import pywraplp
import qecmethods as qm
print(qm.version("ortools"),pywraplp.Solver.CreateSolver("SCIP").SolverVersion(),qm.loadq().__name__)
PY
wait "$p"
date -u
