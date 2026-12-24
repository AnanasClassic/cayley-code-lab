"""Independent exact-distance comparison with fixed table size and time."""
import random,json,itertools
from packholdplan import FAMILIES,data,make,presentation,store
from prepare import canonical,digest
RUNS=(81455182,81455183,81455184)
ARMS={'radius':('best-radius',(1,1)),'shared':('shared',(2,1)),
      'priced':('memory',(2,1)),'fine':('shared',(2,2)),
      'whole':('whole',None),'pairs':('pairs',None),'bits':('bits',None),
      'mix':('hybrid',None),'balance':('balance',None)}
SECONDS=180.
POWER=23
MAXIMUM=24
NODES=500
def generate():
    for g,f in enumerate(FAMILIES):
        for j,(B,c,setting)in enumerate(itertools.product((48,68),(39,43,47),range(3))):
            seed=512272941+1000*g+j
            n,A,blocks=data(seed,f,B,c,setting)
            raw=('\n'.join(f'{v:0{n}b}'[::-1]for v in A)+'\n').encode()
            width,r,sha=canonical(raw)
            assert width==n
            yield dict(id=f'tierhold{g:02d}{j:03d}',seed=seed,family=f,B=B,c=c,setting=setting,n=n,k=n-r,
                r=r,sha256=digest(raw),rref_sha256=sha)
def plan():
    rows=list(generate())
    rng=random.Random(274153058)
    groups=[]
    for c,setting,key in rng.sample(list(itertools.product((39,43,47),range(3),RUNS)),27):
        items=[v['id']for v in rows if (v['c'],v['setting'])==(c,setting)]
        assert len(items)==24;rng.shuffle(items)
        groups.extend([[x,key,rng.sample(list(ARMS),len(ARMS))]for x in items])
    return rows,dict(groups=groups,seconds=SECONDS,power=POWER,maximum=MAXIMUM,nodes=NODES)
if __name__=='__main__':
    rows,planning=plan()
    assert len(rows)==len(set(v['rref_sha256']for v in rows))==216
    import mergepanel
    mergepanel.fresh('tierhold',[dict(**x,rref=x['rref_sha256'])for x in rows])
    store('tierhold.json',rows)
    store('results/tierhold/plan.json',planning)
    print('tierhold',len(rows),len(planning['groups'])*len(ARMS),[(s,min(x[s]for x in rows),max(x[s]for x in rows))for s in ('n','k','r')])
