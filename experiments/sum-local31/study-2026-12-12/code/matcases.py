"""Small inner encoders with mixed dimensions and nonconstant weights."""
import json,random,sys,math
from pathlib import Path
from collections import Counter
import panels
from prepare import canonical,digest
import mergepanel

BITS=(1,)
T=(1,2,3)
P=(1,2,4,7)
Q=(1,2,4,8,15)
E=(1,2,4,8,16,31)
H=(1,2,4,8,7,11,13)
X=H+(14,)
F=(1,2,4,3,7)
Y=(1,2,3,4,5,6)
Z=(1,2,4,8,3,6,12,9)
A=(1,2,4,8,16,3,6,12,24,17)
B=(1,2,4,8,16,3,5,9,17)
C=(1,2,4,8,3,5,6,7,9,10,11,12,13,14)
STANDARD={
    'parity4':[(P,1.)],
    'parity5':[(Q,1.)],
    'parity6':[(E,1.)],
    'H7':[(H,1.)],
    'H8':[(X,1.)],
    'short6':[(Y,1.)],
    'two-triangles':[(F,1.)],
    'ring5':[(A,1.)],
    'center5':[(B,1.)],
    'punctured4':[(C,1.)],
    'bits-H7':[(BITS,.5),(H,.5)],
    'parity4-H8':[(P,.38),(X,.62)],
    'mixed-ranks':[(BITS,.3),(T,.25),(F,.25),(Z,.2)],
    'mixed-shapes':[(P,.20),(H,.35),(Y,.25),(A,.2)],
    'unequal-H7':[(H+(1,1,1,1,1,1),.6),(BITS,.4)],
    'unequal-forms':[(F+(7,)*7,.3),(T+(1,2,2),.3),(BITS,.4)]}
def check(c):
    p=max(c).bit_length()
    assert 1<=p<=5 and all(1<<j in c for j in range(p))
    return p
def definition(name,bound):
    kinds=STANDARD[name]
    phi=sum(f*len(c)/check(c)for c,f in kinds)
    cap=int(976/phi)
    m=round(220+(bound-220)*(min(440,cap)-220)/220)
    group=[(list(c),round(m*r/check(c)))for c,r in kinds]
    assert all(v>=2 for _,v in group)
    return group
def instance(group,k,seed):
    rng=random.Random(seed)
    m=sum(check(c)*a for c,a in group)
    rows=panels.random_rows(m,k,rng)
    start=0;n=m
    for c,a in group:
        p=check(c)
        for t in range(a):
            seen=set()
            for v in c:
                if v not in seen and v&(v-1)==0:seen.add(v)
                else:
                    rows.append((1<<n)^(v<<start));n+=1
            start+=p
    assert start==m and n==sum(a*len(c)for c,a in group)
    return panels.rawtext(n,panels.scramble(n,rows,rng,True))
def case(name,bound,rate,seed,run=0):
    group=definition(name,bound);m=sum(check(c)*a for c,a in group)
    k=round(m*rate/100)
    return instance(group,k,seed),dict(classes=group,M=m,bound=bound,rate=rate,repeat=run)
def generated(label,tag,data,family,seed,write=True):
    raw,p=data;n,r,sha=canonical(raw);k=n-r
    assert n<=1024 and r>=80 and 21<=k<=512,(tag,n,k)
    if write:
        path=Path('inputs',tag+'.txt')
        if path.exists():assert path.read_bytes()==raw
        else:path.write_bytes(raw)
    return dict(id=tag,stage=label,family=family,seed=seed,n=n,k=k,r=r,J=0,L=0,z=0,
            params=p,sha256=digest(raw),rref_sha256=sha,rref=sha,target=None,target_kind='unlabeled')
def store(label,records):
    p=Path(label+'.json')
    mergepanel.fresh(label,records)
    blob=json.dumps(records,indent=2)+'\n'
    if p.exists():assert p.read_text()==blob
    else:p.write_text(blob)
    print(label,len(records),[(s,min(v[s]for v in records),max(v[s]for v in records))for s in ('n','k','r')])
def make(label):
    import diverse
    start,shapes,extra={'matdev':(995823117,[(b,r)for b in (264,392)for r in (37,52,68)],False),
        'matfit':(159342291,[(b,r)for b in (240,330,417)for r in (38,53,64)],False),
        'matlong':(74192735,[(b,r)for b in(288,410)for r in (35,50,65)],True)}[label]
    out=[]
    for j,g in enumerate(STANDARD):
        for l,(v,t)in enumerate(shapes):
            seed=start+1000*j+l;ident=f'{label}{j:02d}{l:03d}'
            out.append(generated(label,ident,case(g,v,t,seed),g,seed))
    if extra:
        for i,g in enumerate(diverse.ALL,len(STANDARD)):
            for q in range(len(shapes)):
                seed=start+1000*i+q;idx=6+q+(q%2)*6
                raw,p=diverse.create(g,idx,seed);p.update(construction=idx)
                out.append(generated(label,f'{label}{i:02d}{q:03d}',(raw,p),g,seed))
    store(label,out)
def remake(v):
    p=v['params'];f=v['family']
    if f in STANDARD:
        raw=instance(p['classes'],round(p['M']*p['rate']/100),v['seed'])
    else:
        import diverse
        raw=diverse.create(f,p['construction'],v['seed'])[0]
    assert digest(raw)==v['sha256']
    return raw
if __name__=='__main__':make(sys.argv[1])
