from math import comb
from cycleverify import limits,arith
def shape(v):
    a,rule,*q=v["arc"];r=[q[2*i:2*i+2]for i in range(a)]
    return a,rule,r,q[2*a:]
def quota(W,a,j,b,style):
    # floor(bW/a), reducing by one on a tie before the wrap.
    z,h=divmod(W*b,a)
    if not h and j+b<a and style!=2:z-=1
    return z
def verify(info,v,mode):
    n,h,G,col=info;a,rule,r,pi=shape(v)
    assert a==len(v["sets"])>=2 and v['e']==0
    assert rule=={'arcPlain':1,'arcLoose':2}.get(mode,0)
    assert sorted(pi)==list(range(1,n+1))
    W=v['w'];assert W>=1
    for j,(q,s,ev,u) in enumerate(v['sets']):
        b,style=r[j];assert 0<b<a and style in (0,rule)
        lo=j*n//a;hi=(j+b)*n//a
        assert (j+b-1)*n//a<lo+len(u)<=hi and u==(pi*2)[lo:lo+len(u)]
        d=1+quota(W,a,j,b,style)
        assert q==d+ev*(d%2)
    assert v['b']==max(b for b,_ in r)
def lower(v,L):
    a,rule,r,pi=shape(v)
    # Search by weight independently of the formula used in C++.
    for w in range(1,v['w']+1):
        if any(quota(w,a,j,b,style)>=L[j] for j,(b,style) in enumerate(r)):
            return w
    return v['w']+1
def check(v,levels,j,t,idx,rule,n):
    a,style,r,pi=shape(v)
    b,z=r[j];m=len(v['sets'][j][-1])
    i1,i2,count,fraction,*pairs=v['band'][str(idx)]
    assert i1==i2==-2 and fraction==1 and rule==z+1
    cons=[]
    if z!=1:
        for i in range(1,b):
            end=(j+i)*n//a-j*n//a;assert 1<=end<m
            cons.append((end,0,quota(v['w'],a,j,i,z)))
    ok,x,y=limits(m,t,cons)
    assert pairs==[k for p in zip(x,y)for k in p]
    num,counters=arith(m,t,ok,x,y)
    assert min(4000000000000000000,num)==count
    return counters
