"""Worst-case visibility of a minimum word in a random greedy information set."""
from functools import lru_cache
from fractions import Fraction
from math import comb

def griesmer(h,d):
    if h<0 or d<1:raise ValueError((h,d))
    return sum(1+((d-1)>>i)for i in range(h))

@lru_cache(maxsize=65536)
def spheres(h,d):
    if h==0:return 0
    if h==1:return d
    even=1-d%2
    r=(d-1)//2
    def accept(n):return sum(comb(n,j)for j in range(r+1))<=(1<<(n-h))
    l=h+d-2-even
    r1=h*d-even
    while r1-l>1:
        m=(l+r1)//2
        if accept(m):r1=m
        else:l=m
    return r1+even

@lru_cache(maxsize=4096)
def lower_profile(k,d,improved=True):
    """Minimum support lower bounds, indexed by remaining dimension."""
    if d<1 or k<0:raise ValueError((k,d))
    y=[0];g=0
    for h in range(1,k+1):
        g+=1+((d-1)>>(h-1))
        z=max(g,y[-1]+1)
        if improved:z=max(z,spheres(h,d))
        y.append(z)
    return y

def disjoint(columns,permutation=None):
    """Greedy partition into independent sets. Empty loops are omitted."""
    B=[]
    for j in (permutation if permutation is not None else range(len(columns))):
        x=columns[j]
        if x<0:raise ValueError(j)
        if not x:continue
        for L in B:
            u=x
            while u:
                t=u.bit_length()-1
                if t not in L:break
                u^=L[t]
            if u:
                L[t]=u
                break
        else:B.append({x.bit_length()-1:x})
    return [len(a)for a in B]

def packing(k,sizes,copies=1):
    if not copies>0 or any(not 0<x<=k for x in sizes):raise ValueError("invalid independent-set sizes")
    return [(sum(max(0,h+x-k)for x in sizes)+copies-1)//copies for h in range(k+1)]

def combine(k,d,support=(),improved=True):
    base=lower_profile(k,d,improved)
    if not support:return base
    if len(support)!=k+1:raise ValueError("wrong number of dimensions")
    return [max(x,y)for x,y in zip(base,support)]

def counts(d,L,cap=None,t=None):
    """Weights of a dominating Markov chain at rank t; truncation loses mass."""
    k=len(L)-1
    if t is None:t=k
    if cap is None:cap=min(k,d)
    if d<1 or not 0<=t<=k or cap<0:raise ValueError()
    v=[1]+[0]*min(d,t,cap);mass=1
    for h in range(k,k-t,-1):
        n=L[h]
        if n<d:raise ValueError('bad support')
        for x in range(min(len(v)-1,k-h+1),0,-1):
            v[x]=(n-d+x)*v[x]+(d-x+1)*v[x-1]
        v[0]*=n-d
        mass*=n
    if cap>=min(d,t):assert sum(v)==mass
    return v,mass

def success(d,L,a=1,t=None):
    if a<0:return Fraction()
    u,m=counts(d,L,a,t)
    return Fraction(sum(u),m)

def fixed(k,d,a=1,profile=(),enhanced=True):
    return success(d,combine(k,d,profile,enhanced),a)

def order_cost(k,a):
    return sum(comb(k,i)for i in range(1,min(k,a)+1))

def at_most(k,cap,a,profile=(),n=None,enhanced=True):
    """Uniform lower hit bound over any minimum distance from 1 to cap.
    n may be an upper bound on the number of nonzero columns of G.
    """
    if not k>=1 or not cap>=1 or a<1:raise ValueError()
    z=Fraction(1);where=1
    for d in range(a+1,cap+1):
        L=combine(k,d,profile,enhanced)
        if n is not None and L[k]>n:continue
        q=success(d,L,a)
        if q<z:z=q;where=d
    return z,where

def repetitions(p,alpha=Fraction(1,100)):
    """Smallest R with (1-p)^R <= alpha. Large exponents use a one-sided
    rational enclosure by fixed-point powering, never optimistic logs.
    """
    p=Fraction(p);alpha=Fraction(alpha)
    if not 0<p<=1 or not 0<alpha<1:raise ValueError()
    if p==1:return 1
    def enough(r):
        if r<=1024:return (1-p)**r<=alpha
        z=1-p
        bits=max(128,r.bit_length()+abs(alpha.denominator.bit_length())+64)
        # Exact equality could obstruct a rounding test. Check whether
        # the denominator of alpha can even accommodate this power.
        if r<=alpha.denominator.bit_length():return z**r<=alpha
        while True:
            B=1<<bits
            def powfix(up):
                def rnd(a,b):return (a+(b-1)*up)//b
                v=B;y=rnd(z.numerator*B,z.denominator);j=r
                while j:
                    if j&1:v=rnd(v*y,B)
                    y=rnd(y*y,B);j>>=1
                return v*alpha.denominator
            if powfix(1)<=B*alpha.numerator:return True
            if powfix(0)>B*alpha.numerator:return False
            bits*=2
    hi=1
    while not enough(hi):hi*=2
    lo=0
    while hi-lo>1:
        m=(hi+lo)//2
        if enough(m):hi=m
        else:lo=m
    return hi

def fixed_miss(p,r,bits=100):
    """An upper bound on (1-p)^r in [0,1] with integer outward rounding."""
    if not 0<=p<=1 or r<0 or bits<1:raise ValueError()
    z=1-Fraction(p);B=1<<(bits+r.bit_length())
    x=(z.numerator*B+z.denominator-1)//z.denominator;v=B
    while r:
        if r&1:v=(v*x+B-1)//B
        x=(x*x+B-1)//B;r>>=1
    return Fraction(v,B)

