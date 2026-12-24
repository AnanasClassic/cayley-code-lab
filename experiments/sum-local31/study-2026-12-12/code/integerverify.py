from math import gcd,comb
from cycleverify import limits,arith
def shape(v):
    a,b,last,variant,*args=v['integer']
    req=args[:3*a:3]+[v['w']]
    pi=args[3*a:]
    pos=args[1:3*a:3]+[len(pi)]
    wid=args[2:3*a:3]
    R=[y-x for x,y in zip(req,req[1:])]*2
    P=[y-x for x,y in zip(pos,pos[1:])]*2
    return a,b,last,variant,pi,pos,R,P,wid
def verify(info,v,mode):
    n,H,G,cols=info
    a,b,last,variant,pi,pos,R,P,wid=shape(v)
    assert a==len(v["sets"])>=2 and v["b"]==b and 1<=b<a and gcd(a,b)==1 and 0<=last<a
    assert {i*b%a for i in range(a)}==set(range(a))
    assert variant in (0,1,2,3) and variant=={'intPlain':1,'intFinal':2,'intRaw':3}.get(mode,0)
    assert pos[0]==0 and all(y>0 for y in R+P) and sum(R)==2*v['w']
    assert sorted(pi)==list(range(1,n+1))
    T=[sum(R[j:j+b])for j in range(a)]
    assert sum(T)==v['w']*b
    for j,(q,s,ev,u) in enumerate(v['sets']):
        assert sum(P[j:j+b-1])<len(u)==wid[j]<=sum(P[j:j+b])
        assert u==(pi*2)[pos[j]:pos[j]+len(u)]
        d=T[j]+(j==last)
        assert q==d+ev*(d%2)
def lower(v,L):
    a,b,last,A,pi,pos,R,P,wid=shape(v)
    if all(t>=q for t,(q,*_)in zip(L,v['sets'])):return v['w']+1
    for w in range(1,v['w']):
        if any(w*sum(R[j:j+b])>=v['w']*t for j,t in enumerate(L)):return w
    return v['w']
def check(v,levels,j,t,idx,rule,n):
    a,b,last,A,pi,pos,R,P,wid=shape(v)
    m=wid[j];W=v["w"];A0=rule-1
    assert A0 in (0,A)
    z=v["band"][str(idx)]
    i1,i2,count,fraction,*pairs=z
    assert i1==i2==-3 and fraction==1
    cons=[]
    exact=t==sum(R[j:j+b])
    if exact:
        assert j==last
        if not A0&2:
            for h in range(1,b+1):
                s=sum(R[j:j+h])
                l=(j+h-b)%a
                q=sum(P[l:l+b])-wid[l]
                end=sum(P[j:j+h])
                cons.append((end-q,s,t))
                if h<b:cons.append((end,0,s))
    elif not A0&1:
        for h in range(1,b):
            cons.append((sum(P[j:j+h]),0,sum(R[j:j+h])))
    ok,x,y=limits(m,t,cons)
    assert pairs==[k for p in zip(x,y)for k in p]
    num,counters=arith(m,t,ok,x,y)
    assert min(4000000000000000000,num)==count
    if exact and not A0&2:
        product=1
        for h in range(b):
            l=(j+h+1-b)%a
            q=sum(P[l:l+b])-wid[l]
            product*=comb(P[j+h]-q,R[j+h])
        assert product==num
    return counters
