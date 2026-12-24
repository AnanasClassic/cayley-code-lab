"""Exhaustive verification over every labelled binary subspace through length six."""
from flatprefix import *
from prefixbounds import *
from itertools import permutations
from math import prod
from collections import Counter
import random,sys
def independent_basis(W):
    span={0};p=[]
    for u in points(W):
        if u not in span:
            p.append(u);span.update([v^u for v in span])
    assert len(span)==W.bit_count()
    return p
def brute(h):
    m=len(h);all0=(1<<m)-1
    r=[rank(h[i]for i in points(S))for S in range(1<<m)]
    out=[Counter()for _ in range(r[-1]+1)]
    for v in permutations(range(m)):
        u=0;out[0][all0]+=1
        for i in v:
            add=u|(1<<i)
            if r[add]>r[u]:u=add;out[r[u]][u^all0]+=1
    return out,r
def sample(m,limit=None):
    levels=lattice(m)[0]
    cases=[(b,W)for b,L in enumerate(levels)for W in L]
    rng=random.Random(84163664+m)
    if limit is not None and len(cases)>limit:cases=rng.sample(cases,limit)
    exactgp=redcount=smallcount=inequalities=states=0
    base=fact(m)+1
    # Each monomial is uniquely encoded by the mask of its variables.
    vals=[base**(1<<i)for i in range(m)]
    powtab=[base**x for x in range(1<<m)]
    for b,W in cases:
        R=independent_basis(W)
        K=transpose(R,m);H=dual(K)
        assert rank(K)==b and rank(H)==m-b
        result,rs=brute(H)
        for t,Q in enumerate(result):
            exact=scalar_product(K,vals,t)
            assert exact==sum(q*powtab[u]for u,q in Q.items()),(m,b,W,t)
            exactgp+=1
        for X in (range(1<<m)if m<=4 else [rng.getrandbits(m),R[0]if R else (1<<m)-1]):
            v=X.bit_count();lim=transitions(K,X)
            for t,Q in enumerate(result):
                z=[0]*(v+1)
                for u,q in Q.items():
                    z[(X&u).bit_count()]+=q
                    if t==m-b:continue
                    p=u^((1<<m)-1)
                    x=(p&X).bit_count()
                    available=[j for j in points(u)if rs[p|(1<<j)]>t]
                    w=sum((X>>j)&1 for j in available)
                    (a,c),(d,e)=lim(x,t-x)
                    assert a*len(available)<=w*c and w*e<=d*len(available)
                    states+=1
                assert z==histogram(K,X,t),(m,W,t,z,histogram(K,X,t))
                redcount+=1
                delta=rng.randint(0,v)
                assert z[:delta+1]==histogram(K,X,t,delta)
                smallcount+=1
                for a in range(v+1):
                    f,g=simple(K,X,t,a)
                    ok=Fraction(sum(z[:a+1]),fact(m))
                    l,h=cdf_bounds(K,X,t,a,True)
                    assert f<=l<=ok<=h<=g,(m,K,t,a,X,(f,l,ok,h,g))
                    inequalities+=1
    print(m,len(cases),len(cases)*fact(m),exactgp,redcount,smallcount,inequalities,states,flush=True)
if __name__=="__main__":
    for m in range(7):sample(m,8 if '--short'in sys.argv else None)

