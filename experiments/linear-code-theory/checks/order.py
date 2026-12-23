"""Checks for the ordered greedy scan without a second shuffle."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial
from bases import greedy_table, members


def skips():
    cols=(1,2,4,3,1,2,0)
    n,r=len(cols),3
    k=n-r
    law,ranks,_=greedy_table(cols,r)
    obs=Counter()
    for perm in permutations(members((1<<n)-1)):
        P=[]
        B=0
        for pos,u in enumerate(perm):
            if ranks[B|u]>ranks[B]:
                B|=u
                P.append(u)
            if len(P)==r:
                break
        obs[tuple(P),pos+1-r]+=1
    z=F(21,20)
    cases=0
    worst=F(0)
    for B in law:
        I=tuple(members(((1<<n)-1)^B))
        for P in permutations(members(B)):
            p=F(1)
            moment=F(1)
            dist={0:F(1)}
            for a,bit in enumerate(P):
                s=sum(P[:a])
                X=sum(ranks[s|f]==a for f in I)
                total=n-a
                p/=total-X
                moment*=F(total-X,1)/(total-z*X)
                nxt=defaultdict(F)
                for old,prob in dist.items():
                    tail=F(1)
                    for j in range(X-old+1):
                        q=F(X-old-j,total-old-j)
                        nxt[old+j]+=prob*tail*(1-q)
                        tail*=q
                    assert tail==0
                assert sum(nxt.values())==1
                dist=nxt
            mgf=sum(x*z**j for j,x in dist.items())
            assert mgf<=moment
            worst=max(worst,mgf/moment)
            for d in range(k+1):
                assert F(obs[P,d],factorial(n))==p*dist.get(d,0)
                cases+=1
    return dict(orders=factorial(n),ordered_bases=len(law)*factorial(r),
                joint_cases=cases,tilt=str(z),max_moment_ratio=str(worst),errors=0)


def edge_order(vertices):
    return [tuple(sorted((u,v))) for i,u in enumerate(vertices) for v in vertices[:i]]


def monotonicity():
    n=5
    count=0
    for seq in permutations(range(n)):
        prev=edge_order(seq)
        for e in prev:
            for a in e:
                w=[u for u in seq if u!=a]
                for j in range(seq.index(a)+1,n):
                    nxt=edge_order(w[:j]+[a]+w[j:])
                    assert set(nxt[nxt.index(e)+1:]).issubset(prev[prev.index(e)+1:])
                    count+=1
    return dict(n=n,orders=factorial(n),moves=count,errors=0)


def competitors(pool,m,pref):
    # The two marked endpoints are 0 and 1. Other vertices of the target are
    # on the right and have been omitted. Sample m-2 non-targets in total.
    prefix=set(pref)
    V=[i for i in pool if i not in prefix]
    res=[]
    for S in combinations(V,m-2-len(prefix-{0,1})):
        for tail in permutations(S+tuple(sorted({0,1}-prefix))):
            order=pref+tail
            assert len(order)==m
            edges=edge_order(order)
            res.append(edges[edges.index((0,1))+1:])
    return res


def retained():
    pool=tuple(range(2,8))
    prefixes=((),(0,),(1,),(0,1),(2,),(0,2),(2,0))
    small=competitors(pool,4,())
    data={p:competitors(pool,5,p) for p in prefixes}
    def hits(sets,x):
        def later(edge_list):
            return sum((x[i]^x[j])==x[1] for i,j in edge_list)
        cnt=Counter(later(z) for z in sets)
        return [F(sum(v for j,v in cnt.items() if j<g),len(sets)) for g in (1,2,3)]
    count=0
    for rest in product(range(2),repeat=7):
        x=(0,)+rest
        broad=hits(small,x)
        for pref,seq in data.items():
            skip=len(set(pref)-{0,1})
            avoid=F(comb(6-skip,2),comb(6,2))
            for p,q in zip(hits(seq,x),broad):
                assert p*avoid<=q
                count+=1
    return dict(cases=count,prefixes=len(prefixes),labelings=128,depths=[1,2,3],errors=0)


def run():
    return dict(skips=skips(),moves=monotonicity(),prefix=retained())


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

