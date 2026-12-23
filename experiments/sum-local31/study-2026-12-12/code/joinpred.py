"""Finite-length balanced rotations, including variable widths, on a common cost scale."""
from functools import lru_cache
from math import comb
from cutlib import constrained
from exaudit import counts as oldcounts
MAX=5000000
def dpcost(m,t,b):
    M=m-t
    assert len(b)==t and b[0]==M+1 and b[-1]==0
    builds=probes=peak=0
    for j,(x,y)in enumerate(zip(b,b[1:]),1):
        assert x>=y
        if not x or y==M+1:continue
        l,r=sorted((comb(j+x-1,j),comb(m-j-y,t-j)))
        builds+=l;probes+=r;peak=max(peak,l)
    return builds,probes,peak
def counts(m,t,plan):
    mode,p,h,l,*args=plan
    if mode==6:return dpcost(m,t,args)
    if mode==2:
        r=m-l
        assert 1<=l<m and 1<=p<t and p in(t*l//m,(t*l+m-1)//m)
        shifts=l if l==r and 2*p==t else m
        return shifts*comb(l,p),shifts*comb(r,t-p),comb(l,p)
    if mode==1:
        assert (p-1)*m<t*l<p*m and 1<=h<=l and p>=1 and t>p
        r=m-l-1
        full=comb(r+h-1,t-p);last=comb(r+m%h-1,t-p)if m%h else 0
        return (m//h)*full+last,m*comb(l-1,p-1),full
    return oldcounts(m,t,mode,p,h)
@lru_cache(None)
def dp(m,t,unit=False):
    # A complete monotone schedule may also omit ranks at both ends.
    # Two passes for the stored table, one for the stream.
    M=m-t;data={M+1:(0,(M+1,))}
    for j in range(1,t):
        d={}
        for x,(cost,path) in data.items():
            for y in (range(x+1)if j+1<t else [0]):
                if not x or y==M+1:v=0
                else:
                    if max(j,t-j)>8:continue
                    l,r=sorted((comb(j+x-1,j),comb(m-j-y,t-j)))
                    if l>MAX:continue
                    v=l*(1 if unit else 2)+r
                if y not in d or d[y][0]>cost+v:
                    d[y]=(cost+v,path+(y,))
        data=d
    if 0 not in data:raise ValueError(('infeasible',m,t))
    score,steps=data[0]
    l,r,peak=dpcost(m,t,steps)
    assert score==l*(1 if unit else 2)+r
    return steps
@lru_cache(None)
def plans(m,t):
    if not 2<=t<=min(16,m):raise ValueError((m,t))
    arms={}
    def add(tag,mode,p=0,h=0,l=0,b=()):
        z=(mode,p,h,l,*b)
        try:V=counts(m,t,z)
        except AssertionError:
            if mode==5:return
            raise
        if min(V)<1 or V[2]>MAX:return
        score=2*V[0]+V[1]
        val=(score,z)
        if tag not in arms or val<arms[tag]:arms[tag]=val
    for p in range(max(1,t-8),min(t-1,8)+1):
        q=t-p
        add('fixed',0,p)
        for l in range(p,m-q+1):
            if p in(t*l//m,(t*l+m-1)//m):
                add('rotAny',2,p,0,l)
                if l in (m//2,m-m//2):add('rotHalf',2,p,0,l)
            if (p-1)*m<t*l<p*m and m-l-1>=q:
                for B in range(1,l+1):add('anchor',1,p,B,l)
        if p>=2:
            for mode in (3,4):
                r=t-p+mode-2
                if r>=t or r>8:continue
                for b in range(p,m-r+1):add('faces',mode,p,b)
    add('path',5,100,MAX)
    add('dp',6,b=dp(m,t))
    return {k:v[1]for k,v in arms.items()}
if __name__=='__main__':
    for m,t in [(57,5),(65,6),(72,7),(89,8),(100,8)]:
        print(m,t,{k:(v[:4],counts(m,t,v)[:2])for k,v in plans(m,t).items()})
