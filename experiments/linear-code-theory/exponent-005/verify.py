"""Exhaustive finite checks of the success probability identities, n=6."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb, prod
from collections import Counter

def bases(n,r):
    # Each row space is produced once in reduced row echelon form.
    for piv in combinations(range(n),r):
        cs=[(i,j) for i,p in enumerate(piv) for j in range(p+1,n) if j not in piv]
        for mask in range(1<<len(cs)):
            a=[1<<i for i in piv]
            for b,(i,j) in enumerate(cs):
                if mask>>b&1:a[i]|=1<<j
            yield a

def check(n,r):
    k=n-r;sets=[sum(1<<i for i in c) for c in combinations(range(n),r)]
    words=Counter();ok=Counter();steps=0;count=0
    for A in bases(n,r):
        count+=1
        code=[x for x in range(1,1<<n) if all((x&h).bit_count()%2==0 for h in A)]
        assert len(code)==2**k-1
        words.update(x.bit_count() for x in code)
        for B in sets:
            if any((x&B)==x for x in code):continue
            good=[x for x in code if (x&~B).bit_count()==1]
            assert len(good)==k
            steps+=k
            ok.update(x.bit_count() for x in good)
    assert count==prod((2**n-2**i) for i in range(r))//prod((2**r-2**i) for i in range(r))
    kap=prod(1-Q(2**i,2**r) for i in range(r))
    full=prod(1-Q(2**i,2**n) for i in range(r))
    full_x=prod(1-Q(2**i,2**(n-1)) for i in range(r))
    assert Q(steps,count*len(sets)*k)==kap/full
    print('n r rowspaces B*free-coordinate valid',n,r,count,steps)
    for j in range(1,r+2):
        assert Q(ok[j],steps)==Q(comb(r,j-1),2**r)
        assert Q(ok[j],words[j]*j*comb(n-j,r-j+1))==kap/full_x
        assert Q(words[j],count)==comb(n,j)*Q(2**k-1,2**n-1)
        print('j',j,'conditioned on pivot invertibility',Q(ok[j],steps),'rank given split and word',kap/full_x)
if __name__=='__main__':
    for r in (2,3,4):check(6,r)
