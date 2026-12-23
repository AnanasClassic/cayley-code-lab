"""Time-limited instrumentation of codedistance 0.0.6."""
import hashlib
import inspect
import os
from importlib.metadata import version
from time import CLOCK_MONOTONIC, clock_gettime

import numpy as np
BACKEND = os.getenv("STUDY_QDIST_BACKEND", "package")
if BACKEND == "core":
    import qdist_core as distance
elif BACKEND == "package":
    from codedistance import distance
    if version("codedistance") != "0.0.6":
        raise RuntimeError("expected codedistance==0.0.6")
else:
    raise RuntimeError(f"unknown QDist backend: {BACKEND}")

def clock():
    return clock_gettime(CLOCK_MONOTONIC)

class Deadline(Exception):
    pass

ORIGINAL = distance.QDistEvol
SOURCE = inspect.getsource(ORIGINAL)
SOURCE_HASH = hashlib.sha256(SOURCE.encode()).hexdigest()
ENV = {**vars(distance), "Deadline": Deadline}

def patched_source(text):
    before = "            w, minRows,wRows,nonPivots =  permMinRowsK(S,L,tB,ix)"
    after = "            TrialId += 1"
    if text.count(before) != 1 or text.count(after) != 1:
        raise ValueError("unexpected upstream trial source")
    return text.replace(before, "            deadline()\n" + before).replace(
        after, after + "\n            observe(w, minRows[0])")

exec(compile(patched_source(SOURCE), "<timed QDistEvol>", "exec"), ENV)
TIMED = ENV["QDistEvol"]

def parameters(method, trials=10000):
    return dict(method=method, iterCount=trials, genCount=100, offspring=10, sMut=0.2,
                pMutScale=50, swapPivot=1, tabuLength=0, GF4blockRep=2, regroupPerm=1)

def run(path, method, seed, budget):
    start = clock()
    data = path.read_bytes().splitlines()
    h = np.array([list(x) for x in data], dtype=np.uint8) - 48
    best, count, epochs, events = h.shape[1]+1, 0, 0, []

    def deadline():
        if clock() - start >= budget:
            raise Deadline

    def observe(weight, row):
        nonlocal best, count
        count += 1
        if not 0 < weight < best:
            return
        support = (np.flatnonzero(row) + 1).tolist()
        elapsed = clock() - start
        if elapsed < budget:
            best = int(weight)
            events.append([elapsed, int(weight), support])

    ENV.update(deadline=deadline, observe=observe)
    while clock() - start < budget:
        try:
            TIMED(h, None, params=parameters(method), seed=seed+1000003*epochs)
        except Deadline:
            break
        epochs += 1
    return events, dict(trials=count, epochs=epochs, source_sha256=SOURCE_HASH, backend=BACKEND), clock()-start

def equivalence(path):
    data = path.read_bytes().splitlines()
    h = np.array([list(x) for x in data], dtype=np.uint8) - 48
    ENV.update(deadline=lambda: None, observe=lambda *x: None)
    for method in ("QDistRndMW", "QDistEvol"):
        expected = ORIGINAL(h, None, params=parameters(method, 200), seed=11017)
        actual = TIMED(h, None, params=parameters(method, 200), seed=11017)
        assert expected[0] == actual[0] and np.array_equal(expected[1], actual[1])
        assert np.array_equal(expected[2], actual[2]) and expected[3] == actual[3]
