"""Independent finite checks for the weighted information-set estimate.
The first check enumerates every matrix, every assignment of the costs,
and every threshold for the specified small profiles.
"""
from itertools import product,combinations,permutations,combinations_with_replacement
from collections import Counter
from fractions import Fraction as Q
from math import comb
from weighted import analyze,certificate,count
import random
def masks(costs):
    return [sum(c*((u>>j)&1)for j,c in enumerate(costs))for u in range(1<<len(costs))]
def records(indices):
    return [(1<<i)+(1<<j)for i,j in combinations(indices,2)]+[1<<i for i in indices]
def full(F,R,L,h,K,P,p,t):
    k=len(F);r=len(R);n=k+r
    left=records(range(L-1));right=records(range(L,k-1))
    # Shuffle costs instead of message and residual coordinates.
    plans=[(masks(x),masks(y))for x in sorted(set(permutations(F)))for y in sorted(set(permutations(R)))]
    arg=(L,h,K,P,p,t)
    q=sorted(range(1<<h),key=int.bit_count)[:P]
    every=Counter();first=Counter();N=0
    for A in product(range(1<<r),repeat=k-2):
        a=list(A);a.insert(L-1,0);a.append(0)
        rows=[0]
        for x in a:rows+=[v^x for v in rows]
        bucket=[[]for _ in range(1<<h)]
        for x in left:bucket[rows[x]%(1<<h)].append(x)
        ok=[]
        for y in right:
            for z in q:
                for x in bucket[rows[y]%(1<<h)^z][-K:]:
                    b=x+y
                    if ((rows[b]>>h)%(1<<p)).bit_count()<=t:
                        ok.append((b,rows[b]))
        assert len(ok)==len(set(ok))
        for l,v in plans:
            seq=[l[x]+v[y]for x,y in ok]
            every.update(seq)
            if seq:first[min(seq)]+=1
            N+=1
    for W in range(sum(F)+sum(R)+1):
        m=Q(sum(v for j,v in every.items()if j<=W),N)
        mu,ub=analyze(F,R,W,*arg)
        assert m==mu,(F,R,W,m,mu)
        if min(F)>=max(R):
            a,b,lo,d,e=certificate(F,R,W,*arg)
            freq=Q(sum(v for j,v in first.items()if j<=W),N)
            assert a==mu and b==ub and lo<=freq<=mu
    print('weighted exhaustive',F,R,arg,'configurations',N,flush=True)
    return N
def dominance():
    rng=random.Random(13672341);ctr=0;fails=0;other=0
    for n,k in [(6,4),(7,4),(8,5),(9,6),(10,6),(11,7)]:
        for i in range(24):
            v=sorted([rng.randint(1,4)for _ in range(n)],reverse=True)
            W=rng.randint(1,sum(v))
            profile=tuple(Q(rng.randint(0,7),7)for _ in range(k+1))
            gamma=tuple(Q(rng.randint(0,5),5)for _ in range(n-k+1))
            a,b=count(v[:k],v[k:],W,profile,gamma)
            q=[rng.randrange(8)for _ in range(n)]
            cols=[rng.randrange(1,1<<k)for _ in range(n)]
            cols[-k:]=[1<<j for j in range(k)]
            def rank(m):
                s={0}
                for u in m:s=s|{c^u for c in s}
                return len(s).bit_length()-1
            G=[]
            for j in range(n):
                if rank(cols[x] for x in G+[j])>len(G):G.append(j)
            assert len(G)==k
            g,h=count([v[u]for u in G],[v[u]for u in range(n)if u not in G],W,profile,gamma)
            for F in sorted(set(tuple(sorted(i))for i in combinations(v,k))):
                R=list(v)
                for x in F:R.remove(x)
                e,f=count(F,R,W,profile,gamma)
                assert e<=f<=b
                ctr+=1;fails+=e>a
            bests=set()
            for I in combinations(range(n),k):
                if rank(cols[x]for x in I)<k:continue
                F=tuple(sorted((v[x]for x in I),reverse=True))
                assert all(x<=v[y]for x,y in zip(F,G))
                if F in bests:continue
                bests.add(F)
                R=[v[x]for x in range(n)if x not in I]
                e,f=count(F,R,W,profile,gamma);other+=1
                assert f<=h
    assert fails>0
    print('envelope',ctr,'strict raw counterexamples',fails,'matroid check',other)
def main():
    n=sum(full(*a)for a in [
        ((2,2,1,1),(1,1,1,1),2,2,1,2,1,0),
        ((1,1,1,1,2),(1,2,2,1),3,2,1,3,2,1),
        ((3,2,2,2,2,2),(2,1,1),4,1,2,1,1,1),
        ((3,2,1,1,1,1),(1,1,1),3,2,1,3,1,0),
        ((1,1,1,1,1,1,1),(1,1,1),4,1,1,2,2,0)])
    print('total',n)
    dominance()
    # The raw table objective need not be maximized by the heaviest basis.
    args=(2,1,1,2,0,0)
    a,b=analyze((3,1,1,1),(1,1),2,*args)
    c,d=analyze((1,1,1,1),(3,1),2,*args)
    assert a<c and c<=d<=b
    print('unit-pair counterexample',a,b,c,d)
if __name__=='__main__':main()
