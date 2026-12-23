"""Independent, label-free search panel. Preserve provenance of all construction parameters.
The driver passes only H and method-independent timer and seed information.
"""
from pathlib import Path
from random import Random
from collections import Counter,deque
from math import gcd
import json
import panels as p
from prepare import canonical,digest
from mixedplan import modify
from regular import graph
from mergepanel import fresh
import costcases as local

LEGACY=p.families+['mixed-rows','swaps','qc-sparse']
DENSE=['long-dense','small-rate','large-rate','field-image']
SPARSE=['accumulate','high-degree','sparse-dense','coupled']
LOCAL=['triples','varied','nested','grid']
OTHER=['product','concatenated','tail-biting','graphic']
ALL=LEGACY+DENSE+SPARSE+LOCAL+OTHER
def field(rng,z,j):
    # GF(16) in the basis 1, x, x^2, x^3 with x^4 + x + 1 = 0.
    def mul(a,b):
        u=0
        while b:
            if b&1:u^=a
            a=(a<<1)^(19 if a&8 else 0);b>>=1
        return u
    W=[[[mul(a,1<<b)>>c&1 for b in range(4)]for c in range(4)]for a in range(16)]
    rows=[]
    for i in range(j):
        a=[rng.randrange(16)for _ in range(z-j)]+[int(i==l)for l in range(j)]
        for t in range(4):
            rows.append(sum(W[x][t][r]<<(4*s+r)for s,x in enumerate(a)for r in range(4)))
    assert p.rank(rows)==4*j
    return rows

def sections(rng,z,b=7):
    # Two independent permutations for each offset and each variable block.
    # Three offsets give variable degree three and check degree 2, 4 or 6.
    h=[0]*((b+2)*z)
    for t in range(b):
        for v in range(2):
            for j in range(3):
                order=rng.sample(range(z),z)
                for i,x in enumerate(order):h[(t+j)*z+x]|=1<<((2*t+v)*z+i)
    return 2*b*z,h

def accum(rng,z):
    # Four appearances per information symbol. Each adjacent pair goes into
    # a distinct accumulator equation. A permutation in each half avoids repeats.
    q=[]
    for i in range(2):
        a=rng.sample(range(z),z)
        while True:
            b=rng.sample(range(z),z)
            if not any(x==y for x,y in zip(a,b)):break
        q.extend((x,y)for x,y in zip(a,b))
    h=[(1<<x)|(1<<y)|(1<<(z+i))|((1<<(z+i-1))if i else 0)for i,(x,y)in enumerate(q)]
    return 3*z,h

def graph_code(rng,z,degree):
    edges=set()
    for t in range(degree):
        while True:
            perm=rng.sample(range(z),z)
            if not any((i,u) in edges for i,u in enumerate(perm)):break
        edges.update(enumerate(perm))
    adj=[[]for _ in range(2*z)];h=[0]*(2*z)
    for j,(u,v)in enumerate(sorted(edges)):
        v+=z;h[u]|=1<<j;h[v]|=1<<j;adj[u].append(v);adj[v].append(u)
    best=len(edges)+1
    for root in range(2*z):
        dist=[-1]*(2*z);dist[root]=0
        Q=deque([(root,-1)])
        while Q:
            i,prev=Q.popleft()
            if 2*dist[i]>=best:continue
            for u in adj[i]:
                if prev==u:continue
                if dist[u]!=-1:best=min(best,dist[i]+dist[u]+1)
                else:dist[u]=dist[i]+1;Q.append((u,i))
    assert 4<=best<=len(edges)and best%2==0
    return len(edges),h,best

def factor(rng,n,k):
    assert 1<k<=17
    while True:
        h=p.random_rows(n,k,rng)
        g=p.check_from_gen(n,h)
        assert len(g)==k
        best=n;x=0
        for i in range(1,1<<k):
            x^=g[(i&-i).bit_length()-1];best=min(best,x.bit_count())
            if best<3:break
        if best>=3:return g,best
def product(rng,a,b,k,l):
    g,d=factor(rng,a,k);v,t=factor(rng,b,l)
    rows=[sum(y<<(b*i)for i in range(a)if x>>i&1)for x in g for y in v]
    h=p.check_from_gen(a*b,rows);assert len(h)==a*b-k*l
    return a*b,h,dict(lengths=[a,b],dimensions=[k,l],distances=[d,t],exact=d*t)
def concat(rng,z,rate):
    # Independent random binary outer code and repeated binary [7,4,3] inner.
    k=round(4*z*rate)
    g=p.check_from_gen(4*z,p.random_rows(4*z,k,rng))
    enc=[(u<<3)|((3 if u&1 else 0)^(5 if u&2 else 0)^(6 if u&4 else 0)^(7 if u&8 else 0))for u in range(16)]
    assert min(u.bit_count()for u in enc[1:])==3
    a=[sum(enc[(u>>(4*i))&15]<<(7*i)for i in range(z))for u in g]
    return z*7,p.check_from_gen(z*7,a)

def create(g,i,seed):
    r=Random(seed);extra={};mix=False
    n=318+10*i+r.randrange(6);rate=[.45,.34,.56,.63,.40,.52][(i%6+i//6)%6]
    k=round(n*rate)
    if g in LEGACY:
        if g=='RM-punctured'and 354<=n<365:n+=12
        return p.create(g,i,n,k,r,True)
    if g in LOCAL:
        f=[.22,.44,.74,.57,.40,.81][(3*i+i//3)%6]
        return (local.more if g in local.extra else local.case)(g,n,k,f,seed)
    if g=='long-dense':
        n=607+12*i+r.randrange(7);k=round(n*(.43+.03*(i%6)))
        h=p.random_rows(n,k,r)
    elif g in ['small-rate','large-rate']:
        n+=51;rate=(.19+.02*(i%5)if g=='small-rate'else .67+.02*(i%5))
        h=p.random_rows(n,round(rate*n),r)
    elif g=='field-image':
        z=96+3*i+r.randrange(3);h=field(r,z,round(z*(1-rate)));n=4*z;mix=True
    elif g=='accumulate':
        n,h=accum(r,126+5*i)
    elif g=='coupled':
        n,h=sections(r,29+i)
    elif g=='high-degree':
        j=[5,6,6,7,5,7][i%6];l=[10,10,11,11,9,12][i%6]
        z=49+2*(i%10)
        raw=graph(j,l,z,'switched',seed)
        h=[int(q[::-1],2)for q in raw.splitlines()];n=l*z;extra.update(j=j,l=l,z=z)
    elif g=='sparse-dense':
        j,l=[(3,6),(4,7),(4,9),(3,7),(5,9),(5,11)][i%6]
        z=52+2*(i%8);n=l*z
        u=['switched','rows','strong'][i//6]
        raw=modify(j,l,z,u,seed)[0]
        h=[int(q[::-1],2)for q in raw.splitlines()]
        d=round(n*(.03+.04*(i%2)))
        h.extend(r.getrandbits(n)for _ in range(d));mix=True;extra.update(j=j,l=l,z=z,extra=d,source=u)
    elif g=='product':
        a=18+i%5;b=20+(i//3)%5
        n,h,extra=product(r,a,b,a-7,b-8);mix=True
    elif g=='concatenated':
        n,h=concat(r,50+2*i,.60+.04*(i%6));mix=True
    elif g=='tail-biting':
        z=180+5*i;n=2*z
        degree=6+i%6
        shifts=[0]+r.sample(range(1,19),degree-1)
        h=[(1<<(z+j))|sum(1<<((j+t)%z)for t in shifts)for j in range(z)]
        extra['shifts']=shifts
    elif g=='graphic':
        n,h,b=graph_code(r,122+4*i,3+i%2);extra['exact']=b
    else:raise KeyError(g)
    return p.rawtext(n,p.scramble(n,h,r,mix)),extra
def build(label='diverse',start=671752683,count=18):
    assert len(ALL)==len(set(ALL))==32 and count<=18
    cases=[]
    for i,g in enumerate(ALL):
        for j in range(count):
            seed=start+i*10000+j
            b,meta=create(g,j,seed);n,r,key=canonical(b)
            assert n<=1024 and 80<=r<=512 and 30<=n-r<=512,(g,j,n,n-r,r)
            h=f'{label}{i:02d}{j:03d}'
            path=Path('inputs',h+'.txt')
            if path.exists():assert b==path.read_bytes()
            else:path.write_bytes(b)
            cases.append(dict(id=h,n=n,k=n-r,r=r,w=-1,family=g,seed=seed,params=meta,sha256=digest(b),rref=key,
                       rref_sha256=key,stage=label,target=meta.get('exact'),target_kind='exact' if 'exact'in meta else 'unlabeled'))
        print(g,len(cases),flush=True)
    fresh(label,cases)
    Path(label+'.json').write_text(json.dumps(cases,indent=2)+'\n')
    print(label,len(cases),[(q,min(x[q]for x in cases),max(x[q]for x in cases))for q in ('n','k','r')])
if __name__=="__main__":build()
