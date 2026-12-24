"""Families with a known dimension of the subspace generated at weight <= D.
An auxiliary short-check matrix is never sent to any solver. Pure Python.
"""
import json,random,hashlib
from pathlib import Path
from certify import read,member,insert
def digest(b):return hashlib.sha256(b).hexdigest()
def raw(n,h):return ''.join(f"{z:0{n}b}"[::-1]+"\n"for z in h).encode()
def canonical(h,n):
    L=[0]*n
    for v in h:insert(L,v)
    for i,b in enumerate(L):
        if b:
            for j in range(i+1,n):
                if L[j]>>i&1:L[j]^=b
    return [v for v in L if v]
def dual(h,n):
    L=canonical(h,n)
    piv={x.bit_length()-1:x for x in L}
    F=[j for j in range(n)if j not in piv]
    return [sum(1<<j for j,x in piv.items()if x>>i&1)|(1<<i) for i in F]
def permute(h,pi):
    out=[]
    for x in h:
        a=0
        while x:
            t=x&-x;a|=1<<pi[t.bit_length()-1];x^=t
        out.append(a)
    return out
def fields(n,D,rng):
    # Odd power sums through 2*ceil(D/2)-1. Even powers are automatic.
    m=max(7,n.bit_length());poly={7:0x83,8:0x11d,9:0x211,10:0x409}[m]
    N=(1<<m)-1;v=1;gen=[]
    for _ in range(N):
        gen.append(v);v<<=1
        if v>>m:v^=poly
    assert len(set(gen))==N and v==1
    exps=rng.sample(range(N),n);H=[]
    for p in range(1,D+1,2):
        terms=[gen[(t*p)%N]for t in exps]
        for j in range(m):H.append(sum(1<<i for i,x in enumerate(terms)if x>>j&1))
    return H
def subspace(n,D,k,rng):
    H=fields(n,D,rng);X=dual(H,n)
    assert len(X)>=k
    # Mix independently so that a subset has no fixed-zero coordinates.
    T=[0]*len(X);W=[]
    while len(W)<k:
        z=rng.getrandbits(len(X))
        if not insert(T,z):continue
        row=0
        while z:
            p=z&-z;z^=p;row^=X[p.bit_length()-1]
        W.append(row)
    assert all(not ((x&y).bit_count()&1)for x in H for y in W)
    return W
def consecutive(l,start):return ((1<<l)-1)<<start
FAMILIES=('empty','single','separate','common','mixed','blocks')
def make(n,r,D,f,seed):
    rng=random.Random(seed);d=None;V=[]
    if f in ('empty','single','separate','common'):
        s={'empty':0,'single':1,'separate':6,'common':10}[f]
        b=D//2 if f=='common'else 0
        Z=[consecutive(b,0)|consecutive(D-b,b+i*(D-b))for i in range(s)]
        c=b+s*(D-b)
        Q=subspace(n-c,D,r-s,rng)
        V=Z+[rng.getrandbits(c)|(x<<c)for x in Q]
        if s:d=D
        space='kernel'
    elif f=='mixed':
        T=[0]*n
        while len(V)<r:
            v=sum(1<<i for i in rng.sample(range(n),D))
            if insert(T,v):V.append(v)
        Z=V[:];s=r;space='row'
    elif f=='blocks':
        assert n%2==0
        m=n//2;s=min(round(.405*n),r-round(.08*n));T=[0]*m;Z=[]
        while len(Z)<s:
            v=sum(1<<i for i in rng.sample(range(m),D//2))
            if insert(T,v):Z.append(v|(v<<m))
        A=subspace(m,D,r-s,rng)
        V=Z.copy()
        for v in A:
            y=rng.getrandbits(m);V.append(y|((y^v)<<m))
        space='row'
    else:raise ValueError(f)
    assert len(Z)==s and len(canonical(Z,n))==s and max((v.bit_count()for v in Z),default=0)<=D
    assert len(canonical(V,n))==r
    H=V[:]if space=='row'else dual(V,n)
    for j in range(25*len(H)):
        i,l=rng.sample(range(len(H)),2);H[i]^=H[l]
    pi=list(range(n));rng.shuffle(pi)
    H=permute(H,pi);truth=permute(Z,pi)
    assert len(canonical(H,n))==len(H)
    return H,truth,d,space
SHAPES=[(364,.38,8),(428,.45,9),(568,.50,10),(632,.52,8),
        (346,.57,9),(448,.61,10),(578,.63,11),(790,.49,12),
        (658,.36,12),(696,.56,6),(532,.47,8),(808,.535,11)]
def panel(label,shapes,count,seed):
    data=[];prev=set()
    for path in Path('.').glob('*.json'):
        if path.stem==label:continue
        v=json.loads(path.read_bytes())
        if type(v)==list:prev.update(x.get('rref',x.get('rref_sha256'))for x in v if type(x)==dict)
    for f,fam in enumerate(FAMILIES):
        for j,(n0,rate,D)in enumerate(shapes):
            for i in range(count):
                n=n0+4*i;r=round(rate*n)
                key=seed+f*10000+100*j+i
                H,Z,d,space=make(n,r,D,fam,key)
                name=label+f'{f}{j:02d}{i}'
                blob=raw(n,H);path=Path('inputs',name+'.txt')
                if path.exists():assert path.read_bytes()==blob
                else:path.write_bytes(blob)
                # Same canonical orientation as the other experiments.
                R=canonical([int(q,2)for q in blob.splitlines()],n)
                key0=digest('\n'.join(f'{x:0{n}b}'for x in reversed(R)).encode())
                assert key0 not in prev;prev.add(key0)
                data.append(dict(id=name,stage=label,family=fam,shape=j,n=n,dim=r,D=D,space=space,rank_short=len(Z),minimum=d,seed=key,
                           rref_sha256=key0,sha256=digest(blob),truth=digest(raw(n,canonical(Z,n)))))
        print(fam,len(data),flush=True)
    Path(label+'.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=="__main__":
    panel('assuredev',[(328,.42,8),(428,.52,9),(506,.6,10),(610,.55,11),(764,.455,12),(682,.61,12)],1,178928434)
    panel('assurehold',SHAPES,5,178554563)
