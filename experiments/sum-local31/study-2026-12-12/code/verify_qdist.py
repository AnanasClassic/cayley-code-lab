#!/usr/bin/env python3
"""Compare the timed classical path against both original package functions."""
import inspect
from pathlib import Path

import numpy as np
from codedistance import distance

import qdist
import qdist_core

CHECKS = [
    ("small1", 200), ("BZ_20", 200), ("AJ_80", 200),
    ("final03", 1000), ("H-102", 1000)
]

def trace(module, h, method, seed, trials):
    events = []
    env = {**vars(module), "observe":lambda w, row: events.append((int(w), row.tobytes())),
           "deadline":lambda: None}
    text = qdist.patched_source(inspect.getsource(module.QDistEvol))
    exec(compile(text, "<validation>", "exec"), env)
    result = env["QDistEvol"](h, None, params=qdist.parameters(method,trials), seed=seed)
    assert len(events) == trials
    return (result[0], result[1].tobytes(), result[2].tobytes(), result[3]), events

for name, trials in CHECKS:
    raw = Path("inputs",f"{name}.txt").read_bytes().splitlines()
    h = np.array([list(x) for x in raw], dtype=np.uint8)-48
    for method in ("QDistRndMW", "QDistEvol"):
        seed = 971113
        full, full_trace = trace(distance,h,method,seed,trials)
        core, core_trace = trace(qdist_core,h,method,seed,trials)
        assert full == core and full_trace == core_trace, (name, method)
        unmodified = distance.QDistEvol(h,None,params=qdist.parameters(method,trials),seed=seed)
        assert full == (unmodified[0], unmodified[1].tobytes(), unmodified[2].tobytes(), unmodified[3])
        print(name, method, trials, full[0], flush=True)
