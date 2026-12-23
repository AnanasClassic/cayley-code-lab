"""Extremal laws for the entire path of counts in a greedy basis.
A colour is specified by a bit mask. All probabilities use rational arithmetic.
"""
from functools import lru_cache
from fractions import Fraction
from math import comb
from flatprefix import rank,points,choose

@lru_cache(None)
def occupants(v,l,j,h):
    """Pr[at least h classes in j draws from (v-l+1, 1,...,1)]."""
    if h<=0:return Fraction(1)
    if h>min(l,j):return Fraction()
    if not 0<l<=v or j>v:raise ValueError((l,v,j))
    # With d singleton classes, the large class is present iff d<j.
    return Fraction(sum(choose(l-1,d)*choose(v-l+1,j-d)
                    for d in range(h-1,min(l-1,j)+1)if d+(d<j)>=h),comb(v,j))

@lru_cache(maxsize=131072)
def race(v,l,u,i,h):
    """Pr[h-th class before the i-th unmarked position].
    v excludes loops in the contraction. They are ignored in this race.
    """
    if h<=0:return Fraction(1)
    if h>l:return Fraction()
    if i>u:return Fraction(1)
    if not 1<=i<=u:raise ValueError(i)
    return sum(comb(i+j-1,j)*comb(u-i+v-j,v-j)*occupants(v,l,j,h)
               for j in range(h,v+1))/comb(u+v,v)

def lower(v,l,u,d,t,h,completion=None):
    """Pr[X_t >= h] at the lower extremum. Optional completion is a vector
    of prefix rank tails Pr[rk of first i columns of Y >= t-h+1], i=0..u.
    """
    if not(0<=l<=v and bool(l)==bool(v)and 0<=d<=u and 0<=t<=l+d):
        raise ValueError((v,l,u,d,t))
    if h<=0 or h<=t-d:return Fraction(1)
    if h>min(l,t):return Fraction()
    g=t-h+1
    if completion is None:return race(v,l,u,g,h)
    f=completion
    if len(f)!=u+1 or f[0]!=0 or f[u]!=1:raise ValueError('bad rank distribution')
    return sum((f[i]-f[i-1])*race(v,l,u,i,h)for i in range(g,u+1)if f[i]!=f[i-1])

def interval(columns,X,t,h,restricted=False):
    """Bounds Pr[# selected marks >= h]. If restricted=True enumerate
    subsets of each colour to retain the two restriction rank distributions.
    """
    m=len(columns)
    def one(mask,a):
        ys=[columns[i]for i in range(m)if not(mask>>i&1)]
        u=len(ys);d=rank(ys);l=rank(columns)-d
        v=sum(rank(ys+[columns[i]])>d for i in points(mask))
        f=None
        if restricted and 0<t-a+1<=d:
            if u>22:raise ValueError('too many subsets for exact rank distribution')
            cnt=[0]*(u+1)
            for T in range(1<<u):
                if rank(ys[j]for j in points(T))>=t-a+1:cnt[T.bit_count()]+=1
            f=[Fraction(q,comb(u,i))for i,q in enumerate(cnt)]
        return lower(v,l,u,d,t,a,f)
    return one(X,h),1-one((1<<m)-1-X,t-h+1)

def min_exposure(s,v,t,h):
    """Universal upper bound Pr[X_t>=h] for a marked set of size <=v."""
    if not 0<=t<=s or v<0:raise ValueError((s,v,t))
    v=min(v,s)
    return Fraction(sum(comb(v,i)*choose(s-v,t-i)for i in range(max(0,h),min(v,t)+1)),comb(s,t))

def safe_count(s,v,order,risk):
    """Largest greedy prefix guaranteed to omit at most risk mass
    via the order cut, without knowing the marked word itself.
    """
    if risk<0 or risk>1 or order<0:raise ValueError((risk,order))
    a=0;b=s+1
    while b-a>1:
        m=(a+b)//2
        if min_exposure(s,v,m,order+1)<=risk:a=m
        else:b=m
    return a

