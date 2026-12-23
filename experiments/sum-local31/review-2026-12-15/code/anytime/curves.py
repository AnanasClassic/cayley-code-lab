"""Recompute exact step curves from basis-model-research.zip. Requires Python and NumPy."""
import csv, json, math, sys
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
import numpy as np

PANELS = [
    ('dense_sum', 'main', 'dense', 'SUM', 1, 8, 128),
    ('repeat_sum', 'control/control', 'dense', 'SUM', 2, 8, 64),
    ('dense_local31', 'main', 'dense', 'local31', 1, 8, 96),
    ('long_sum', 'transfer', 'long', 'SUM', 2, 60, 16)
]
B = 20_000
SEED = 10151226

def trajectories(rows, family, reference, lo, hi, size):
    groups = defaultdict(lambda: defaultdict(dict))
    for a in rows:
        if a['family'] != family or a['method'] not in ['model', reference]:
            continue
        if reference == 'local31' and a['n'] > 4096:
            continue
        assert a['events'][0][0] <= lo and a['sec'] >= hi
        assert a['events'][-1][1] == a['weight']
        runs = groups[(a['n'], a['k'], a['id'])][a['method']]
        assert a['seed'] not in runs
        runs[a['seed']] = a['events']
    assert len(groups) == size
    keys = sorted(groups)
    nseeds = 1 if family == 'long' else 2
    unit = math.lcm(*(n for n,k,ident in keys))
    times = sorted({float(lo), float(hi)} | {t for d in groups.values()
                   for runs in d.values() for series in runs.values()
                   for t,w in series if lo < t <= hi})
    t = np.array(times)
    # Integer arithmetic preserves all exact ties across lengths.
    delta = np.zeros((size, len(times)), dtype=np.int64)
    for i, key in enumerate(keys):
        d = groups[key]
        assert len(d['model']) == nseeds and d['model'].keys() == d[reference].keys()
        for m, sign in [('model', 1), (reference, -1)]:
            for series in d[m].values():
                u, w = zip(*series)
                assert np.all(np.diff(u) >= 0) and np.all(np.diff(w) < 0)
                idx = np.searchsorted(u,t,side='right') - 1
                assert idx.min() >= 0
                delta[i] += sign * (unit // key[0]) * np.asarray(w)[idx]
    return keys, t, delta, 100 / (unit * nseeds * size)

def band(keys, raw, scale):
    by_cell = defaultdict(list)
    for i,(n,k,ident) in enumerate(keys):
        by_cell[n,k].append(i)
    count = len(next(iter(by_cell.values())))
    assert all(len(c)==count for c in by_cell.values())
    if count == 1: # no variation estimate per cell
        return None
    rng = np.random.default_rng(SEED)
    values = np.asarray(raw, dtype=float)
    deviation = []
    for _ in range(B//500):
        weights = np.zeros((500,len(keys)))
        for cell in by_cell.values():
            weights[:,cell] = rng.multinomial(count,[1/count]*count,500) - 1
        deviation.extend(np.max(np.abs(weights @ values),axis=1))
    assert len(deviation)==B
    return float(np.quantile(deviation,.95,method='higher')*scale)

def analyze(z, tag, file, family, ref, lo, hi, size, writer):
    rows = json.loads(z.read(file+'.json'))
    keys,t,raw,scale = trajectories(rows, family, ref, lo, hi, size)
    d = raw.sum(axis=0)*scale
    margin = band(keys,raw,scale)
    dt = np.diff(t)
    share = [float(dt[s].sum()/(hi-lo)) for s in (d[:-1]<0,d[:-1]==0,d[:-1]>0)]
    assert np.isclose(sum(share), 1.0)
    for ti,di in zip(t,d):
        writer.writerow([tag,ti,di,'' if margin is None else di-margin,
                         '' if margin is None else di+margin])
    return dict(matrices=size,reference=ref,interval_s=[lo,hi],times=len(t),min_pp=float(min(d)),
                max_pp=float(max(d)),mean_pp=float(dt @ d[:-1]/(hi-lo)),end_pp=float(d[-1]),
                fraction_ahead_tied_behind=share,band_halfwidth_pp=margin,
                envelope_pp=None if margin is None else [float(min(d)-margin),float(max(d)+margin)])

if __name__ == '__main__':
    with ZipFile(sys.argv[1]) as z, open('steps.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['panel','seconds','model_minus_reference_pp','lower_band','upper_band'])
        result={panel[0]:analyze(z,*panel,writer) for panel in PANELS}
    report = json.dumps(result,indent=2,allow_nan=False)
    Path('intervals.json').write_text(report+'\n')
    print(report)
