"""Fixed exact-distance panel. The seed of each random presentation is separate."""
import random,json,hashlib,itertools,sys
from pathlib import Path
from flatdistance import ones
from prepare import canonical,digest
FAMILIES={
 'parity3':(3,), 'parity5':(5,), 'parity7':(7,), 'parity9':(9,),
 'mixture35':(3,5), 'mixture39':(3,9), 'mixture47':(4,7),
 'mixture3to9':tuple(range(3,10)), 'with-pairs':(2,2,5,8),
 'unequal':(9,9,9,9,9,9,8,7,5,3),
 'with-free':(3,4,5,6), 'unstructured':()}
RUNS=(53788311,53788312,53788313)
ARMS={'shared':('basis-rank','shared',(2,1)),'radius':('basis-rank','radius',(1,1)),
      'two-radius':('basis-rank','radius',(2,1)),'joint':('basis-rank','shared',(1,1)),
      'extra':('basis-rank','shared',(2,2)),'estimate':('basis-rank','select',(2,1)),
      'reverse':('basis-reverse','shared',(2,1)),'random':('basis-random','shared',(2,1)),
      'cyclic':('basis-cyclic','shared',(2,1)), 'none':('empty','radius',(1,1))}
CAP=25000000
D=12
POW=23
BUDGET=10.
def data(seed,f,B,c,setting):
    rng=random.Random(seed)
    spec=FAMILIES[f]
    sizes=[spec[i%len(spec)]for i in range(B)]if spec else []
    s,L=((c,0),(c//2,c-c//2),(0,c))[setting]
    free=6*B if not spec else B if f=='with-free'else 0
    n=sum(sizes)+free+L
    pi=rng.sample(range(n),n)
    blocks=[];a=0
    for z in sizes:
        blocks.append(pi[a:a+z]);a+=z
    cols=pi[a:a+free]
    info=[j for b in blocks for j in b[:-1]]+cols
    tail=pi[a+free:]
    rows=[sum(1<<j for j in e)for e in blocks]
    for i in range(c):
        x=sum(1<<info[u]for u in ones(rng.getrandbits(len(info))))
        if i>=s:x|=1<<tail[i-s]
        rows.append(x)
    rng.shuffle(rows)
    for it in range(12*len(rows)):
        i,j=rng.sample(range(len(rows)),2);rows[i]^=rows[j]
    return n,rows,blocks
def make(c):return data(c['seed'],c['family'],c['B'],c['c'],c['setting'])
def presentation(c,key):
    n,rows,blocks=make(c);rng=random.Random(c['seed']*417+key)
    pi=rng.sample(range(n),n)
    matrix=[[pi[i]for i in ones(x)]for x in rows]
    rng.shuffle(matrix)
    return n,matrix,pi
def generate():
    for g,f in enumerate(FAMILIES):
        for j,(B,c,setting)in enumerate(itertools.product((40,64),(24,31,37,43),range(3))):
            seed=133642151+1000*g+j
            n,A,blocks=data(seed,f,B,c,setting)
            raw=('\n'.join(f'{v:0{n}b}'[::-1]for v in A)+'\n').encode()
            width,r,sha=canonical(raw)
            assert width==n
            yield dict(id=f'packhold{g:02d}{j:03d}',seed=seed,family=f,B=B,c=c,setting=setting,n=n,k=n-r,
                r=r,sha256=digest(raw),rref_sha256=sha)
def store(where,data):
    p=Path(where);p.parent.mkdir(parents=True,exist_ok=True)
    b=json.dumps(data,indent=2)+'\n'
    if p.exists():assert p.read_text()==b
    else:p.write_text(b)
def plan():
    rows=list(generate())
    rng=random.Random(71317539)
    groups=[[u['id'],k,rng.sample(list(ARMS),len(ARMS))]for u in rows for k in RUNS]
    rng.shuffle(groups)
    return rows,dict(groups=groups,seconds=BUDGET,records=CAP,power=POW,maximum=D)
if __name__=='__main__':
    rows,planning=plan()
    assert len(rows)==len(set(v['rref_sha256']for v in rows))==288
    import mergepanel
    mergepanel.fresh('packhold',[dict(**x,rref=x['rref_sha256'])for x in rows])
    store('packhold.json',rows)
    store('results/packhold/plan.json',planning)
    print('packhold',len(rows),len(planning['groups'])*len(ARMS),[(s,min(x[s]for x in rows),max(x[s]for x in rows))for s in ('n','k','r')])
