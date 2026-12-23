"""Independent capacity test after design on TIERHOLD. No input metadata for search."""
from packholdplan import FAMILIES,data,make,presentation,store
from prepare import canonical,digest
import random,json,itertools
RUNS=(41377503,41377504)
POWERS=(20,23)
SECONDS=120.
MAXIMUM=24
NODES=500
ARMS={
    'radius':('best-radius',(1,1)), 'fine':('shared',(2,2)), 'priced':('memory',(2,1)),
    'pairs':('pairs',None),'mix':('hybrid',None),'sorted':('sorted-hybrid',None),
    'peel':('peel-hybrid',None),'early':('yield-hybrid',None),'paired':('peel-pairs',None)}
def generate():
    for g,f in enumerate(FAMILIES):
        for j,(B,c,setting)in enumerate(itertools.product((44,60),(40,43,46),range(3))):
            seed=38139523+1000*g+j
            n,A,blocks=data(seed,f,B,c,setting)
            raw=('\n'.join(f'{v:0{n}b}'[::-1]for v in A)+'\n').encode()
            width,r,sha=canonical(raw)
            assert width==n
            yield dict(id=f'chainhold{g:02d}{j:03d}',seed=seed,family=f,B=B,c=c,setting=setting,n=n,k=n-r,
                r=r,sha256=digest(raw),rref_sha256=sha)
def plan():
    rows=list(generate())
    rng=random.Random(826352641)
    batches=list(itertools.product((40,43,46),range(3),RUNS,POWERS))
    # Start with a stratum of the hardest residual rate selected by its size.
    rng.shuffle(batches);batches.sort(key=lambda t:-t[0])
    groups=[]
    for c,setting,key,power in batches:
        items=[v['id']for v in rows if (v['c'],v['setting'])==(c,setting)]
        assert len(items)==24;rng.shuffle(items)
        groups.extend([[x,key,power,rng.sample(list(ARMS),len(ARMS))]for x in items])
    return rows,dict(groups=groups,seconds=SECONDS,powers=list(POWERS),maximum=MAXIMUM,nodes=NODES)
if __name__=='__main__':
    rows,planning=plan()
    assert len(rows)==len(set(v['rref_sha256']for v in rows))==216
    import mergepanel
    mergepanel.fresh('chainhold',[dict(**x,rref=x['rref_sha256'])for x in rows])
    store('chainhold.json',rows)
    store('results/chainhold/plan.json',planning)
    print('chainhold',len(rows),len(planning['groups'])*len(ARMS),[(s,min(x[s]for x in rows),max(x[s]for x in rows))for s in ('n','k','r')])
