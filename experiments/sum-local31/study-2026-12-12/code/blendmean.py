"""Exact integer occupancy distribution and success counts for fresh pair tables.
Do not confuse one independent systematic input with a long trajectory on one H."""
from fractions import Fraction as Q
import math,itertools,collections
from math import comb
from functools import lru_cache
def C(n,k):return comb(n,k)if 0<=k<=n else 0
def multiplicity(n,nonzero,K):
    if not nonzero:
        d=comb(n,2)
        return [(d,1)] if d<K else []
    q=[]
    for j in range(0,n//2+1):
        a=j*(n-j)
        if a>=K:break
        q.append((a,comb(n,j)*(1+int(j*2!=n))))
    return q
@lru_cache(maxsize=60)
def distribution(n,B,K,nonzero):
    assert B>=2 and not B%2 and K>=1
    D=B//(2 if nonzero else 1)
    H=[[1]+[0]*(K-1)]
    parts=[multiplicity(i,nonzero,K)for i in range(n+1)]
    for j in range(1,n+1):
        dest=[0]*K
        for i in range(1,j+1):
            if not parts[i]:continue
            u=D*comb(j-1,i-1)-comb(j-1,i)
            v=H[j-i]
            for y,c in parts[i]:
                z=u*c
                for a in range(min(comb(j-i,2)+1,K-y)):
                    dest[a+y]+=z*v[a]
        assert min(dest)>=0 and sum(dest)<=B**j
        H.append(dest)
    return H
def clipped(p,N):
    return len(p)-Q(sum((len(p)-i)*x for i,x in enumerate(p)),N)
@lru_cache(maxsize=5000)
def loads(L,h,K,maxL=0):
    B=1<<h
    counts=[distribution(max(maxL,L),B,K,z)[L]for z in (0,1)]
    e,s=map(lambda x:clipped(x,B**L),counts)
    T=e+(B-1)*s
    U=B*clipped([C(L-1,i)*(B-1)**max(L-1-i,0)for i in range(K)],B**(L-1))
    return T,U
@lru_cache(maxsize=20000)
def g(r,h,p,tau,R,j):
    n=r-h-p
    assert n>=0 and 0<=tau<=p
    return sum(comb(p,b)*sum(comb(n,d)for d in range(min(n,R-j-b)+1))for b in range(tau+1))
def masks(h,P,typ):
    if typ=='ball':return sorted(range(1<<h),key=int.bit_count)[:P]
    if typ=='cube':return list(range(P))
    return list(typ)
def expected(r,L,R,h,K,P,tau,w,p=64,typ='ball',pad=3,maxL=0):
    T,U=loads(L,h,K,maxL)
    if not (pad&1):U=0
    V=R-1 if pad&2 else 0
    def count(t):return sum(g(r,h,p,tau,w-t,z.bit_count())for z in masks(h,P,typ))
    T2=U*V;T3=U*(comb(R,2)-V)+(T-U)*V;T4=(T-U)*(comb(R,2)-V)
    return Q(T2*count(2)+T3*count(3)+T4*count(4),2**r)
def example():
    s=0
    for B in (2,4,8):
        for L in range(2,7):
            if B==8 and L>5:continue
            ctr=[collections.Counter(),collections.Counter()]
            for a in itertools.product(range(B),repeat=L):
                x=collections.Counter(i^j for i,j in itertools.combinations(a,2))
                for u in (0,1):ctr[u][x[u]]+=1
                s+=1
            for K in (1,2,3,7,16):
                for i in (0,1):
                    assert distribution(L,B,K,i)[L]==[ctr[i][x]for x in range(K)]
    print('occupancy vertex tuples',s)
    m=0
    for n in range(3,14):
        for h in range(1,n-1):
            P=min(8,1<<h);p=min(4,n-h)
            for tau in range(p+1):
                for w in range(-1,n+1):
                    a=[g(n,h,p,tau,w,j)for j in range(h+1)]
                    assert a==sorted(a,reverse=True)
                    if n<=7:
                        cnt=[0]*(1<<h)
                        for x in range(1<<n):
                            if x.bit_count()<=w and ((x>>h)&((1<<p)-1)).bit_count()<=tau:cnt[x%len(cnt)]+=1
                        assert cnt==[a[y.bit_count()]for y in range(len(cnt))]
                    m+=1
    print('threshold cases',m)
    for r,L,R in ((200,100,100),(296,143,143)):
        w=round(.25*r)
        for h,K,P,tau in [(9,8,8,18),(9,8,4,18),(8,16,1,19),(10,4,4,18)]:
            T,U=loads(L,h,K)
            cap=min(comb(L,2),(1<<h)*K)
            rates=[expected(r,L,R,h,K,P,tau,w,typ=typ,pad=pad)for typ in ('ball','cube')for pad in (0,3)]
            ratio=rates[0]/rates[2];gain=rates[1]/rates[0]
            print(r,L,R,w,h,K,P,tau,'T, U',float(T),float(U),'retention',float(T/cap),'mu',*[float(z)for z in rates],'ball',float(ratio),'zero',float(gain),flush=True)
if __name__=='__main__':example()
