"""Tiny action-family capacity check. No fitting, no data from other projects."""
from random import Random
from itertools import combinations
from functools import cmp_to_key
from statistics import mean
from math import gcd
def require(ok):
    if not ok: raise ArithmeticError("check failed")
def kernel_basis(H):
    buf={};gens=[]
    for i,x in enumerate(H):
        u=1<<i
        while x:
            j=x.bit_length()-1
            if j not in buf:
                buf[j]=(x,u);break
            y,v=buf[j];x^=y;u^=v
        if not x:gens.append(u)
    return gens
def minima(basis):
    d=10**6;X=[];v=0
    for j in range(1,1<<len(basis)):
        v^=basis[(j&-j).bit_length()-1]
        w=v.bit_count()
        if w<d:X=[];d=w
        if w==d:X.append(v)
    return d,X
def angle(a,b):
    def half(t):return int(t[1]<0 or (t[1]==0 and t[0]<0))
    if half(a)!=half(b):return half(a)-half(b)
    return a[1]*b[0]-a[0]*b[1]
def actions(Z):
    rays={(1,0),(-1,0),(0,1),(0,-1)}
    for (x,y),(a,b) in combinations(Z,2):
        v,w=y-b,a-x
        if v or w:
            g=gcd(v,w);rays.update([(v//g,w//g),(-v//g,-w//g)])
    rays=sorted(rays,key=cmp_to_key(angle))
    directions=rays+[(a+c,b+d) for (a,b),(c,d) in zip(rays,rays[1:]+rays[:1])]+[(0,0)]
    def rank(t):
        a,b=t
        return sum(1<<i for i in sorted(range(len(Z)),key=lambda j:(-a*Z[j][0]-b*Z[j][1],j))[:len(Z)//2])
    return {rank(t) for t in directions}
def score(H,X,B):
    return any((v&~B).bit_count()==1 for v in X) and not kernel_basis([h for i,h in enumerate(H) if B>>i&1])
print("n matrices d_mean actions_mean oracle_hits same_count_random_hits")
for n in (16,24,30):
    rng=Random(16260+n);control=Random(20260+n)
    k=n//2;lo=(1<<(k//2))-1
    obs=[]
    while len(obs)<32:
        H=[rng.getrandbits(k) for _ in range(n)]
        basis=kernel_basis(H)
        if len(basis)!=k: continue
        d,X=minima(basis)
        require(d>0 and all(not sum(((h>>j)&1) for i,h in enumerate(H) if v>>i&1)%2 for v in X for j in range(k)))
        rank=actions([((x&lo).bit_count(),(x&~lo).bit_count()) for x in H])
        uni=[sum(1<<j for j in control.sample(range(n),k)) for _ in range(len(rank))]
        obs.append((d,len(rank),int(any(score(H,X,b) for b in rank)),int(any(score(H,X,b) for b in uni))))
    D,A,O,R=zip(*obs)
    print(n,len(obs),mean(D),mean(A),sum(O),sum(R))
