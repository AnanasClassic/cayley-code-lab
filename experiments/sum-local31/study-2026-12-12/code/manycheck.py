"""Finite sanity checks for the several-list proof, with no search outcomes."""
from math import log,log1p,factorial,comb,prod,exp,sqrt
from collections import Counter
import itertools as it,random
import numpy as np
def entropy(u):return -sum(x*log(x)for x in u if x>0)
def h(x):return entropy([x,1-x])
def constant(r):return (r-1)*log(r/(r-1))/log(r)
def unordered(a,k,ceil):
    if k==1:
        if a<=ceil:yield (a,)
        return
    for j in range((a+k-1)//k,min(a,ceil)+1):
        for v in unordered(a-j,k-1,j):yield (j,)+v
def scalar():
    n=0
    for r in range(2,10):
        c=constant(r)
        assert abs(r*h(1/r)/log(r)-1-c)<1e-12
        if r>2:assert 1/(r-1)<c<1
        for a in range(2,50):
            for v in unordered(a,r,a):
                p=[k/a for k in v]
                z=sum(h(t)for t in p)-(1+c)*entropy(p);n+=1
                assert z>=-1.e-12
                if z<1.e-12 and r>2:assert len(set(v))==1 or max(v)==a
    print('categorical inequality',n,'sorted rational vectors including boundary',flush=True)
def compositions(n,cap):
    if len(cap)==1:
        if cap[0]>=n:yield (n,)
    else:
        for i in range(min(n,cap[0])+1):
            for z in compositions(n-i,cap[1:]):yield (i,)+z
def tables(q,rest):
    if sum(rest)==q:yield (tuple(rest),)
    else:
        for z in compositions(q,rest):
            for r in tables(q,[a-b for a,b in zip(rest,z)]):yield (z,)+r
def exact_rank(a):
    # Fraction-free operations over Q.
    a=[list(r)for r in a];b=0
    for j in range(len(a[0])):
        k=next((k for k in range(b,len(a))if a[k][j]),None)
        if k is None:continue
        a[k],a[b]=a[b],a[k]
        for k in range(b+1,len(a)):
            u,v=a[b][j],a[k][j]
            if v:a[k]=[u*x-v*y for x,y in zip(a[k],a[b])]
        b+=1
    return b
def overlap():
    n=0
    for r,q in ((2,9),(3,9),(4,5),(5,3),(6,2)):
        by=Counter();s=r*q
        for M in tables(q,[q]*r):
            g=[set()for _ in range(2*r)]
            pairs=[]
            for i,j in it.product(range(r),repeat=2):
                if not M[i][j]:continue
                g[i].add(j+r);g[j+r].add(i);pairs.append((i,j+r))
            av=set(range(2*r));sizes=[]
            while av:
                b=[av.pop()];cur=0
                while b:
                    u=b.pop();cur+=u<r;extra=av&g[u];b.extend(extra);av-=extra
                sizes.append(cur)
            c=len(sizes);n+=1
            inc=[[r*int(j in e)-1 for j in range(2*r)]for e in pairs]
            rank=exact_rank(inc)
            assert rank==2*r-c-1
            assert entropy([j/r for j in sizes])+1e-12>=(c-1)*log(r)/(r-1)
            w=factorial(q)**r//prod(factorial(i)for row in M for i in row)
            by[c]+=w
        assert sum(by.values())==factorial(s)//factorial(q)**r
        print('r=',r,'s=',s,'balanced second colourings',sum(by.values()),'components',dict(sorted(by.items())),flush=True)
    print('exact incidence and component checks',n,flush=True)
def scatter():
    # Entire exact conditional entropy chain on random disjoint labelled sets.
    rng=random.Random(30114780)
    for rep in range(200):
        m=rng.randint(6,17);r=rng.randint(2,min(m-1,6));t=rng.randint(r,m-1)
        patterns=list(it.combinations(range(m),t))
        if len(patterns)>97:patterns=rng.sample(patterns,97)
        Z=[]
        for supp in patterns:
            f=[0]*m
            for i in supp:f[i]=rng.randint(1,r)
            Z.append(f)
        def H(rows):
            p=Counter(map(tuple,rows));return entropy([w/len(rows)for w in p.values()])
        Y=[[[int(c==j)for c in line]for line in Z]for j in range(1,r+1)]
        total=sum(H(u)for u in Y)-H(Z)
        acc=risk=gain=0.
        for i in range(m):
            private=[]
            for f in Y:
                counts=Counter(tuple(row[:i])for row in f)
                ones=Counter(tuple(row[:i])for row in f if row[i])
                private.append([ones[tuple(row[:i])]/counts[tuple(row[:i])]for row in f])
            blocks={}
            for a,z in enumerate(Z):blocks.setdefault(tuple(z[:i]),[]).append(a)
            for block in blocks.values():
                weight=len(block)/len(Z);cnt=Counter(Z[v][i]for v in block)
                p=[cnt[j]/len(block)for j in range(r+1)]
                A=sum(h(x)for x in p[1:])-entropy(p)
                sk=sum(p[1:]);d=t/m
                q=[b[block[0]]for b in private]
                KL=sum(x*log(x/y)for x,y in zip(p[1:],q)if x)+sum((1-x)*log((1-x)/(1-y))for x,y in zip(p[1:],q)if x<1)
                acc+=weight*(A+KL)
                risk+=weight*(-h(sk)-sk*log(d)-(1-sk)*log(1-d))
                gain+=weight*(entropy(p)-h(sk))
        assert abs(total-acc)<1.e-9 and abs(risk-(m*h(t/m)-H(Z)+gain))<1.e-9
    print('entropy chain and cost identity',rep+1,'exact finite distributions',flush=True)
if __name__=='__main__':scalar();overlap();scatter()
