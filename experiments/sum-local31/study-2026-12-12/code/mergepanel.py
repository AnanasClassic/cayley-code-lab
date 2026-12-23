from pathlib import Path
from panels import build,families
from sweeptest import positions,gen
import json,random,operator,functools,collections
def fresh(label,cases):
    prev=set()
    for path in Path('.').glob('*.json'):
        if path.stem==label:continue
        vals=json.loads(path.read_bytes())
        if type(vals)!=list:continue
        for v in vals:
            if isinstance(v,dict):prev.add(v.get('rref',v.get('rref_sha256')))
    for v in cases:
        assert v['rref']not in prev,(v['id'],v['rref'])
        prev.add(v['rref'])
def scheme(i):
    n=[91,96,105,109,113,117,120,125,128,131][i]
    rate=[.35,.51,.63,.44,.55,.48,.59,.36,.53,.45][i]
    return n,round(rate*n)
def trial(label='mergehold'):
    assert label=='mergehold'
    A=build(label,75181327,families+['mixed-rows','swaps','qc-sparse'],10,scheme)
    fresh(label,A)
    rng=random.Random(286721605);groups=[];info=collections.Counter()
    for x in A:
        raw=Path('inputs',x['id']+'.txt').read_bytes()
        n,h,g,v=gen(raw);k=len(g)
        for seed,par in [(81391654,-1),(81391655,2)]:
            views=[]
            for t in (5,6,7,8):
                c=11+2*(t-5)+par+(int(x['id'][-1])%3-1)
                assert c<=n-k
                for _ in range(1000):
                    U=positions(v,k,c,rng)
                    if not(t%2 and not functools.reduce(operator.xor,(v[j]for j in U),0)):break
                else:raise ValueError((x['id'],k,c))
                views.append(dict(U=U,t=t,c=c))
                info[len(U)]+=1
            groups.append(dict(name=x['id'],seed=seed,views=views))
    print(sum(info.values()),'views, sizes',min(info),max(info))
    return groups,A,rng
