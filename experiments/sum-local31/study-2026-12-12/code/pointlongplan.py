from horizons import reproduce
import random,json,collections
from pointholdplan import arms as original
def arms():
    a=original()
    assert a['best-finite']==a['late'] and a['same']==a['match-same']
    return {t:a[t]for t in ('late','greedy','limit','same','individual','joins','ordinary','bit')}
def selection():
    rows=json.load(open("pointhold.json"))
    rng=random.Random(926183403)
    bins=collections.defaultdict(list)
    for r in rows:
        meta=r['params']
        bins[r['family'],meta['range'],meta['rate']].append(r['id'])
    assert len(bins)==192 and all(len(g)==2 for g in bins.values())
    return [rng.choice(sorted(bins[key]))for key in sorted(bins)]
if __name__=="__main__":reproduce("pointlong","pointhold",arms(),120.,75784190,selection())
