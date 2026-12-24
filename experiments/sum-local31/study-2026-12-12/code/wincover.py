"""Covers by downsets of prefix counts for binary strings. No code data required.
Origin and bit indices are 0-based. Each schedule is a list of lists of quota
tuples. Lengths may vary between origins. Costs count distinct patterns per origin.
"""
from functools import lru_cache
from itertools import product,combinations,accumulate
from math import comb,gcd
from fractions import Fraction
import random

def cumulative(x):
    return tuple(accumulate(x))
def exact(n,w):
    for u in combinations(range(n),w):
        x=[0]*n
        for i in u:x[i]=1
        yield tuple(x)
def rotate(x,i):return x[i:]+x[:i]
def sub(q,r):return all(i<=j for i,j in zip(q,r))
def hits(schedule,word):
    for i,tests in enumerate(schedule):
        if not tests:continue
        p=cumulative(rotate(word,i))
        if any(sub(p,test) for test in tests):return True
    return False
def brute(schedule,W):
    return next((x for x in exact(len(schedule),W) if not hits(schedule,x)),None)
def count(test):
    v=[1]
    for q in test:
        if q<0:return 0
        v=[x+y for x,y in zip(v+[0],[0]+v)][:q+1]
    return sum(v)
def price(schedule):
    s=0
    for A in schedule:
        if len(A)==1:s+=count(A[0])
        if len(A)>1:
            assert len({len(a)for a in A})==1
            s+=sum(any(sub(cumulative(x),b)for b in A) for x in product((0,1),repeat=len(A[0])))
    return s
def limits(ref,mask,i,m):
    """mask contains higher-priority positions. Return None if inactive."""
    n=len(ref);W=sum(ref)
    v=tuple(t-(mask>>((i+h)%n)&1)for h,t in enumerate(cumulative(rotate(ref,i)),1))
    if any(v[h-1]<max(0,W+h-n)for h in range(1,n+1)):return
    return v[:m]
def associated(ref,order,width):
    n=len(ref);S=[[] for _ in range(n)];mask=0
    assert sorted(order)==list(range(n))
    if type(width)==int:width=[width]*n
    for i in order:
        q=limits(ref,mask,i,width[i])
        if q is not None:S[i]=[q]
        mask|=1<<i
    return S
def reduce_schedule(S,W):
    """Return a missed word or the tightened schedule and a verifiable normal form."""
    n=len(S);assert n>=1 and 0<=W<=n
    width=[len(q[0])if q else 1 for q in S]
    for i,Q in enumerate(S):assert all(1<=len(q)==width[i]<=n for q in Q)
    J=range(n)
    def extend(v,j):return v[j%n]+(j//n)*W
    def legal(v,i):return min(extend(v,i+1),extend(v,i-1)+1)
    def T(v,i):
        return min([legal(v,i)]+[max(extend(v,i+h)-q-1 for h,q in enumerate(bounds,1)) for bounds in S[i]])
    s=[i*W//n for i in J]
    last=[0]*n
    for t in range(1,2*n*n+n+1):
        dec=[i for i in J if s[i]>T(s,i)]
        if not dec:
            y=tuple(extend(s,i+1)-s[i]for i in J)
            assert all(b in (0,1)for b in y)and sum(y)==W and not hits(S,y)
            return dict(miss=y,passes=t)
        for i in dec:s[i]-=1; last[i]=t
        if min(last)>0:break
    else:raise ValueError("descent bound")
    p=sorted(J,key=lambda i:(last[i],i))
    H=[s[i]+Fraction(1+p.index(i),n+1) for i in J]
    assert all(T(H,i)<H[i]for i in J)
    L=H[:]
    for _ in range(n):L=[min(L[i],legal(L,i))for i in J]
    assert all(L[i]<=legal(L,i)for i in J)
    R=[v//1 for v in L]
    ref=tuple(extend(R,i+1)-R[i] for i in J)
    order=sorted(J,key=lambda i:(L[i]%1,L[i]<H[i],i))
    reduced=associated(ref,order,width)
    for i,Q in enumerate(reduced):
        if not Q:continue
        assert L[i]==H[i] and any(sub(Q[0],q)for q in S[i])
    return dict(ref=ref,order=order,schedule=reduced,passes=t)

def optimum(n,m,W):
    """Exponential reference/priority program. Uniform prices and widths."""
    full=(1<<n)-1;best=1<<m;sol=None
    for ref in exact(n,W):
        if any(rotate(ref,j)<ref for j in range(1,n)):continue
        A=[(1<<m)+1]*(full+1);A[0]=0
        prior=[None]*(full+1)
        for mask in range(full):
            if A[mask]>best:continue
            bits=full^mask
            while bits:
                e=bits&-bits;bits-=e;i=e.bit_length()-1
                q=limits(ref,mask,i,m)
                v=A[mask]+(count(q)if q is not None else 0)
                if v<A[mask|e]:A[mask|e]=v;prior[mask|e]=i
        if A[full]<best or A[full]==best and sol is None:
            mask=full;order=[]
            while mask:
                i=prior[mask];order.append(i);mask^=1<<i
            order.reverse();S=associated(ref,order,m)
            assert price(S)==A[full] and brute(S,W)is None
            best,sol=A[full],(ref,order,S)
    assert sol is not None
    return best,sol

def F(m,v):return sum(comb(m,i)for i in range(v))
def transversal(q,m,W):
    if q*m==W:return 1<<m
    v,b=divmod(W+1,q)
    return min(1<<m,(q-b)*F(m,v)+b*F(m,v+1))
def lower(n,m,W):
    """Lower convex envelope, interpolated at (mW+g)/n."""
    if n==W:return Fraction(1<<m)
    g=gcd(m,n);z=Fraction(m*W+g,n)
    pts=[]
    for j in range(m+1):
        y=F(m,j)
        while len(pts)>=2:
            (a,A),(b,B)=pts[-2:]
            if (B-A)*(j-b)<(y-B)*(b-a):break
            pts.pop()
        pts.append((j,y))
    for (a,A),(b,B)in zip(pts,pts[1:]):
        if a<=z<=b:
            return min(Fraction(1<<m),Fraction(n,m)*(A+(z-a)*(B-A)/(b-a)))
    raise ValueError(z)

def quota(a,b,h,W):
    return [[tuple((W*(j//h)-(i+j//h<a))//a if j%h==0 else j for j in range(1,b*h+1))]
        if t%h==0 else [] for t in range(a*h) for i in [t//h]]
def charge(a,b,h,W):
    # recurrence from P' and final tie convolution
    v=[1];e=[0];u=[0]
    for j in range(1,b+1):
        t,r=divmod(j*W,a)
        e.append(0 if r else comb(j*h,t))
        u.append(F(j*h,t+int(r>0)))
        vj,d=divmod(sum(u[k]*v[j-k]for k in range(1,j+1)),j)
        assert not d;v.append(vj)
    return a*v[b]+sum(e[j]*v[b-j]for j in range(1,b+1))
def basic(a,b,h,W):return a*F(b*h,b*W//a+1)
def projection(schedule):
    """Compress an arbitrary list of tests to maximal members."""
    out=[]
    for Q in schedule:
        M=set(Q);out.append([q for q in M if not any(sub(q,v)and q!=v for v in M)])
    return out
def brute_min(n,m,W,inc=False):
    """Independent exhaustive cover. Allows every inclusion or prefix ideal.
    For each unseen word branch on charging its local principal ideal
    at some origin. Uses neither the normal form nor the lower bound.
    """
    loc=list(product((0,1),repeat=m))
    ids={x:i for i,x in enumerate(loc)}
    D=[]
    for x in loc:
        if inc:D.append(sum(1<<i for i,y in enumerate(loc) if sub(y,x)))
        else:D.append(sum(1<<i for i,y in enumerate(loc) if sub(cumulative(y),cumulative(x))))
    full=1<<m
    items=[[(1<<(ids[rotate(x,j)[:m]]+full*j),D[ids[rotate(x,j)[:m]]]<<(full*j))for j in range(n)] for x in exact(n,W)]
    seen=set()
    best=full
    def go(tests):
        nonlocal best
        if tests in seen:return
        seen.add(tests)
        v=None;lim=0
        for opts in items:
            if any(tests&x for x,d in opts):continue
            choices=sorted(((tests|d).bit_count(),tests|d)for x,d in opts)
            if choices[0][0]>=best:return
            key=sum(k>=best for k,d in choices)*(full+1)+choices[0][0]
            if key>lim:v=choices;lim=key
        if v is None:
            best=tests.bit_count();return
        for k,t in v:
            if k>=best:break
            go(t)
    go(0)
    return best,len(seen)
