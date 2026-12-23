"""Independent finite tests of the exact charge for arbitrary rectangular passes.

This file computes the boundary formula, a matching-color certificate for a
concrete (possibly repetitive) schedule, an attaining schedule, and on tiny
graphs an unrelated exhaustive weighted set cover.
"""
from functools import lru_cache
from itertools import combinations_with_replacement,combinations,product
from fractions import Fraction
from random import Random
import sys
from chainprice import design
def transpose(a):
    return tuple(sum(u>j for u in a)for j in range(max(a,default=0)))
def core(r,s,C):
    u,x=divmod(r,C);v,y=divmod(s,C)
    return u*s+v*x+min(x,y)
def costs(a,C):
    b=transpose(a);m,n=len(a),len(b)
    assert a and min(a)>0 and tuple(sorted(a,reverse=True))==a
    rx=[0];ry=[0]
    for v,w in [(a,rx),(b,ry)]:
        for x in v:w.append(w[-1]+(x-1)//C)
    for r,s in enumerate(a+(0,)):
        yield m+n+rx[-1]-rx[r]+ry[-1]-ry[s]+core(r,s,C),r,s
def construct(a,C,r,s):
    b=transpose(a)
    both=[(min(C,l-t),side,t)for side,l in enumerate((r,s))for t in range(0,l,C)]
    L=[0,0];P=[]
    for cnt,u,t in sorted(both,key=lambda z:(-z[0],z[1],z[2])):
        v=[a,b][u]
        assert t==L[u]
        end=v[t]
        if end>L[1-u]:P.append((u,list(range(t,t+cnt)),list(range(L[1-u],end))))
        L[u]+=cnt
    return P
def price(P):return sum(len(u)+len(v)for _,u,v in P)
def check(a,C,P):
    T=[0]*len(a)
    for s,u,v in P:
        assert s in (0,1) and 1<=len(u)<=C and v and len(set(u))==len(u) and len(set(v))==len(v)
        rows,cols=(v,u)if s else(u,v)
        assert 0<=min(rows) and max(rows)<len(a) and 0<=min(cols)and max(cols)<a[0]
        mask=sum(1<<j for j in cols)
        for i in rows:T[i]|=mask
    assert all(t&((1<<d)-1)==(1<<d)-1 for t,d in zip(T,a))
def colors(batches,C):
    # Every active vertex contributes a primary occurrence, extras are appended.
    items=[];repeat=[];active=set()
    for k,U in enumerate(batches):
        for x in U:
            (repeat if x in active else items).append((x,k))
            active.add(x)
    pairs=sorted(items)+repeat
    # Alternating paths in a bipartite incidence multigraph.
    X={};Y={};color={}
    for i,(v,k)in enumerate(pairs):
        x=i//C;y=k
        xx=X.setdefault(x,{});yy=Y.setdefault(y,{})
        a=next(j for j in range(C)if j not in xx)
        b=next(j for j in range(C)if j not in yy)
        if a!=b and a in yy:
            z=yy;j=a;path=[]
            while j in z:
                t=z[j];path.append(t)
                z=X[t//C] if len(path)%2 else Y[pairs[t][1]]
                j=a+b-j
            for t in path:
                j=color[t];del X[t//C][j];del Y[pairs[t][1]][j]
            for t in path:
                j=a+b-color[t];color[t]=j;X[t//C][j]=Y[pairs[t][1]][j]=t
        assert a not in yy and a not in xx
        xx[a]=yy[a]=i;color[i]=a
    for A in [X,Y]:
        for g in A.values():assert all(color[i]==c for c,i in g.items())
    L={x:[] for x in sorted(active)}
    for t,(x,k)in enumerate(pairs):L[x].append(color[t])
    return L,len(repeat)
def certify(a,C,P):
    check(a,C,P)
    b=transpose(a);m,n=len(a),a[0]
    mid=[colors([X for s,X,Y in P if s==k],C)for k in (0,1)]
    (L,t),(R,h)=mid
    r=next((x for x in range(m)if x not in L),m)
    s=a[r]if r<m else 0
    assert all(y in R for y in range(s))
    A=[L[x][0]for x in range(r)];B=[R[y][0]for y in range(s)]
    full=set(range(C))
    def order(v):
        last=v[len(v)//C*C:]
        assert len(set(last))==len(last)
        return last+sorted(full-set(last))
    pi=dict(zip(order(B),order(A)))
    R={x:[pi[y]for y in v]for x,v in R.items()}
    J=list(range(C))
    for side in (L,R):
        for values in side.values():
            for y in values[1:]:
                to=J[values[0]];old=J[y]
                J=[to if x==old else x for x in J]
    assert C-len(set(J))<=t+h
    l={x:J[v[0]]for x,v in L.items()};w={y:J[v[0]]for y,v in R.items()}
    q=[J.count(i)for i in range(C)]
    for u,X,Y in P:
        v=(l,w)[u]
        assert all(sum(v[x]==c for x in X)<=q[c]for c in set(J))
    edges=[(x,y)for x in l for y in range(a[x])if y in w and w[y]==l[x]]
    c0=sum((Fraction(1,q[l[x]]) for x,y in edges if x<r and y<s),Fraction(0))
    total=sum((Fraction(1,q[l[x]])for x,y in edges),Fraction(0))
    assert 2*(core(r,s,C)-c0)<=t+h
    assert total>=c0+sum(a[x]//C for x in l if x>=r)+sum(b[y]//C for y in w if y>=s)
    streams=sum(y in (w,l)[u]for u,X,Y in P for y in Y)
    assert total<=streams
    boundary=next(d for d,i,j in costs(a,C)if (i,j)==(r,s))
    assert 2*price(P)>=2*boundary+t+h
    return t+h
def exact(a,C):
    # Set cover by arbitrary rectangles which may include pairs outside the diagram.
    # No order, peeling or non-repetition is assumed.
    m,n=len(a),a[0]
    masks={}
    for I,J in product(range(1,1<<m),range(1,1<<n)):
        p,q=I.bit_count(),J.bit_count()
        if min(p,q)>C:continue
        P=sum((J&((1<<d)-1))<<(i*n) for i,d in enumerate(a)if I>>i&1)
        if P:masks[P]=min(masks.get(P,m+n+1),p+q)
    items=[[]for _ in range(m*n)]
    for mask,t in masks.items():
        P=mask
        while P:
            i=(P&-P).bit_length()-1;P&=P-1;items[i].append((mask,t))
    @lru_cache(None)
    def f(u):
        if not u:return 0
        return min(t+f(u&~mask)for mask,t in items[u.bit_length()-1])
    return f(sum(((1<<d)-1)<<(i*n) for i,d in enumerate(a)))
def audit(a,C,build=False,stress=False):
    v,r,s=min(costs(a,C))
    assert design([(1,d) for d in a],C)[0]==v,(a,C,v,design([(1,d)for d in a],C))
    if build:
        p=construct(a,C,r,s)
        assert price(p)==v;check(a,C,p)
        if stress:assert certify(a,C,p)==0
    return v
def random_passes(a,C,g):
    left=[set(range(d)) for d in a];P=[]
    while any(left):
        if g.randrange(2):
            x=g.choice([j for j,v in enumerate(left)if v]);y=g.choice(sorted(left[x]))
        else:
            x=next(j for j,v in enumerate(left) if v);y=min(left[x])
        u=g.randrange(2);i,j=(y,x)if u else(x,y)
        d,m=(a[0],len(a))if u else(len(a),a[0])
        X=[i]+g.sample([k for k in range(d)if k!=i],g.randrange(min(C,d)))
        Y=[j]+g.sample([k for k in range(m)if k!=j],g.randrange(m))
        P.append((u,X,Y))
        for r in (Y if u else X):left[r].difference_update(X if u else Y)
    return P
def main(n=8):
    count=0;direct=0
    for m in range(1,n+1):
        for a in combinations_with_replacement(range(1,n+1),m):
            a=a[::-1]
            for C in range(1,min(m,a[0])+1):
                small=m<=4 and a[0]<=4
                v=audit(a,C,small,small)
                if small:
                    assert exact(a,C)==v
                    direct+=1
                count+=1
    print('boundary versus compressed',count,'independent set covers',direct,flush=True)
    g=Random(91831933);dups=0;z=0
    for k in range(3000):
        m=g.randrange(1,26);b=g.randrange(1,26);C=g.randrange(1,17)
        a=tuple(sorted([g.randrange(1,b+1) for i in range(m)],reverse=True))
        val=audit(a,C,True,True)
        P=random_passes(a,C,g);d=certify(a,C,P);dups+=d
        assert price(P)>=val+(d+1)//2
        z+=1
    print('constructive certificates',z,'extra occurrences',dups)
if __name__=='__main__':main(int(sys.argv[1])if len(sys.argv)>1 else 8)
