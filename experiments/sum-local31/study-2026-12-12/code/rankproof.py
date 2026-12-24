"""Verify the allocation for *every* allowed split set on small layers.
Read all tuple fibres directly, check the exact rational marked capacity at
every allowed individual prefix and suffix, and compare to the block formula."""
from math import comb
from fractions import Fraction
from itertools import combinations
from functools import lru_cache
from collections import defaultdict, Counter
import csv,sys
from markproof import allocation
from blocklib import range_cost
@lru_cache(maxsize=256)
def old(m,t,j):
    M=m-t;h=t-j
    cells,_=allocation(m,t,j)
    I={i for i in range(M+1) if j==1 or comb(j-1+i,i)<=comb(h+M-i,h)}
    W={w for w in range(M+1) if h==1 or comb(h-1+w,w)<comb(j+M-w,j)}
    return {k:(Fraction(a,d),Fraction(b,d)) for k,(a,b,d)in cells.items()},I,W
def formula(m,t,J):
    P=(0,*J,t)
    return sum(range_cost(m,t,a,b)for a,b in zip(P,P[1:]))
def check(m,t,J):
    M=m-t
    assert 2<=t<=m//2 and J and list(J)==sorted(set(J))
    P=(0,*J,t)
    L=set();R=set();mass=Fraction();loads=defaultdict(Fraction)
    extra=0
    for S in combinations(range(m),t):
        y=[i-j for j,i in enumerate(S)]
        order=[]
        for a,b in zip(P,P[1:]):
            A=comb(a+y[a],a)
            B=comb(t-b+M-y[b-1],t-b)
            order.append(int(b<t and (not a or A<=B)))
        assert order[0] and not order[-1]and order==sorted(order,reverse=True)
        idx=sum(order);j=P[idx];i=y[j-1];w=M-y[j]
        L.add(S[:j]);R.add(S[j:])
        base,I,W=old(m,t,j)
        if i not in I:
            assert w in W
            # One unit per particular prefix, spread over all continuations.
            a=Fraction(1,comb(t-j+M-i,t-j));b=0;extra+=1
        elif w not in W:
            assert i in I
            a=0;b=Fraction(1,comb(j+M-w,j));extra+=1
        else:a,b=base.get((i,w),(0,0))
        for p,v in [(j,a),(j+1,b)]:
            if not v:continue
            mass+=v
            for cut in J:
                if cut>=p:loads['prefix',S[:cut]]+=v
                else:loads['suffix',S[cut:]]+=v
    target=formula(m,t,J)
    assert mass==len(L)+len(R)==target,(m,t,J,mass,len(L),len(R),target)
    assert max(loads.values())==1
    assert all(loads['prefix',a]==1 for a in L)
    assert all(loads['suffix',a]==1 for a in R)
    return [m,t,','.join(map(str,J)),target,comb(m,t),extra,len(loads)]
def best(m,t,B):
    assert 1<=B<t
    f=lru_cache(None)(lambda a,b:range_cost(m,t,a,b))
    # Exactly B eligible ranks. More ranks cannot increase the optimum.
    d={0:(0,())}
    for l in range(1,B+2):
        v=range(l,t-(B-l)) if l<=B else [t]
        d={b:min((w+f(a,b),r+(b,))for a,(w,r) in d.items()if a<b) for b in v}
    w,r=d[t]
    return w,r[:-1]
def main(N=14):
    summary=Counter()
    with open('tables/rankproof.csv','w',newline='')as f:
        out=csv.writer(f);out.writerow('m t ranks optimum supports extra records'.split())
        for m in range(4,N+1):
            for t in range(2,m//2+1):
                for B in range(1,t):
                    choices=[]
                    for J in combinations(range(1,t),B):
                        row=check(m,t,J);out.writerow(row)
                        choices.append((row[3],J))
                        summary.update(trials=1,paths=row[4],extra=row[5],loads=row[6])
                    assert best(m,t,B)==min(choices)
            print(m,dict(summary),flush=True)
    with open('tables/rank-examples.csv','w',newline='')as f:
        wr=csv.writer(f);wr.writerow(['m','t','budget','optimum','ranks','adjacent','start','all'])
        for m,t in [(70,6),(90,8),(100,9),(100,10),(100,12),(90,11),(100,13),(18,9),(20,10),(100,5)]:
            h=formula(m,t,range(1,t))
            for B in range(1,t):
                w,J=best(m,t,B)
                u,k=min((formula(m,t,range(j,j+B)),j)for j in range(1,t-B+1))
                assert h<=w<=u and len(J)==B
                wr.writerow([m,t,B,w,','.join(map(str,J)),u,k,h])
if __name__=='__main__':main(int(sys.argv[1])if len(sys.argv)>1 else 14)
