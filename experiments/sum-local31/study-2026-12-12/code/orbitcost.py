"""Exact integer checks for the universal cyclic information-block covers.
Portable and offline. Polynomial bit i denotes coefficient of X**i over F2.
"""
from functools import lru_cache as memo0
from math import comb,gcd
from itertools import product
from pathlib import Path
import csv
memo=memo0(None)
def mul(x,y):
    v=0
    while y:
        i=y&-y;v^=x<<(i.bit_length()-1);y-=i
    return v
def div(x,g):
    assert g>0
    q=0
    while x>=1<<(g.bit_length()-1):
        a=x.bit_length()-g.bit_length();q^=1<<a;x^=g<<a
    return q,x
def exact(x,g):
    q,r=div(x,g);assert not r
    return q
def common(x,y):
    while y:x,y=y,div(x,y)[1]
    return x
def sq(x,g):return div(mul(x,x),g)[1]
def factor(f):
    """Split repeated and equal degree factors by the formal derivative and trace."""
    if f<2:return []
    D=f.bit_length()-1
    if D==1:return [f]
    dr=(f&sum(1<<j for j in range(1,D+1,2)))>>1
    if not dr:
        a=sum(1<<i for i in range(D//2+1) if f>>(2*i)&1)
        assert mul(a,a)==f
        return factor(a)*2
    def cut(a):return factor(a)+factor(exact(f,a))
    z=common(dr,f)
    if z!=1:return cut(z)
    y=2
    for d in range(1,D//2+1):
        y=sq(y,f);z=common(y^2,f)
        if z==1:continue
        if z!=f:return cut(z)
        assert D%d==0
        for i in range(D):
            a=1<<i;t=0
            for _ in range(d):t^=a;a=sq(a,f)
            if t not in (0,1):return cut(common(t,f))
        raise AssertionError((f,d))
    return [f]
@memo
def divisors(m):
    F=(1<<m)|1
    all_f={1};v=1
    for p in factor(F):
        v=mul(v,p)
        all_f|={mul(x,p)for x in all_f}
    assert v==F and all(not div(F,x)[1]for x in all_f)
    return sorted(all_f,key=lambda x:(-x.bit_length(),x))
@memo
def phi(n):
    return sum(gcd(j,n)==1 for j in range(1,n+1))
def ds(n):return [a for a in range(1,n+1)if n%a==0]
@memo
def necklace(m,t):
    b=sum(phi(i)*comb(m//i,t//i) for i in ds(gcd(m,t)))
    assert not b%m
    return b//m
@memo
def stair(m,t):
    if t==0 or t==m:return 1
    a=gcd(t,m);M=m//a;T=t//a
    w=[1]
    for j in range(1,a+1):
        q=sum(comb(i*M,i*T)*w[j-i]for i in range(1,j+1))
        assert not q%(j*M);w.append(q//(j*M))
    return w[-1]
@memo
def kraw(m,i):
    a=[1]
    for j in range(1,m+1):
        x=(m-2*i)*a[-1]-(m-j+2)*(a[-2] if j>=2 else 0)
        assert not x%j;a.append(x//j)
    return a
def ideal(m,g):
    """Weight spectrum of words divisible by g, g | X^m+1."""
    d=g.bit_length()-1
    a=[0]*(m+1)
    if m%2==0:
        h=m//2;phi1=(1<<h)-1
        if g in (phi1,(1<<h)+1,mul((1<<h)+1,3)):
            # (y,y) arbitrary or even y, and possibly the extra (y,y+ones).
            for t in range(h+1):
                if g<=1<<h|1 or t%2==0:a[2*t]=comb(h,t)
            if g==phi1:a[h]+=1<<h
            assert sum(a)==1<<(m-d)
            return a
    if min(m-d,d)>19:raise ValueError(('large exact subspace',m,d))
    if m-d<=d:
        v=g
    else:
        z=exact((1<<m)+1,g);v=int(bin(z)[:1:-1],2)
    x=0;a[0]=1
    for j in range(1,1<<min(m-d,d)):
        x^=v<<((j&-j).bit_length()-1);a[x.bit_count()]+=1
    if m-d>d:
        b=[0]*(m+1)
        for i,u in enumerate(a):
            if u:
                for j,q in enumerate(kraw(m,i)):b[j]+=q*u
        assert all(y>=0 and y%(1<<d)==0 for y in b)
        a=[y>>d for y in b]
    assert sum(a)==1<<(m-d)
    return a
@memo
def buckets(m):
    F=(1<<m)+1;S={}
    for f in divisors(m):
        a=ideal(m,f)
        for g,v in S.items():
            if not div(g,f)[1]:
                a=[x-y for x,y in zip(a,v)]
        assert all(x>=0 for x in a)and sum(a)>0
        assert all(not x or t%2==int(bool(div(f,3)[1]))for t,x in enumerate(a))
        S[f]=a
    assert all(sum(a[t]for a in S.values())==comb(m,t)for t in range(m+1))
    assert S[F][0]==1
    return S
@memo
def cycles(m):
    F=(1<<m)+1;A={f:[0]*(m+1)for f in divisors(m)}
    for s in ds(m):
        h=m//s;R=exact(F,(1<<h)+1)
        for g,v in buckets(h).items():
            z=A[mul(R,g)]
            for t,c in enumerate(v):z[t*s]+=phi(s)*c
    for f,u in A.items():
        assert all(not x%m for x in u)
        A[f]=[x//m for x in u]
    assert all(sum(a[t]for a in A.values())==necklace(m,t)for t in range(m+1))
    del A[F]
    return A
def rota(x,m):
    return min(((x<<j)|(x>>(m-j)))&((1<<m)-1)for j in range(m))
def affine(m,u):
    """Orbit counts under multiplication by u and shifts via cycle types."""
    assert gcd(u,m)==1
    c=[0]*(m+1);count=0;x=1
    while True:
        for i in range(m):
            count+=1
            a=[1];seen=set()
            for j in range(m):
                if j in seen:continue
                h=j;v=0
                while h not in seen:
                    seen.add(h);v+=1;h=(h*x+i)%m
                assert h==j
                a=[p+q for p,q in zip(a+[0]*v,[0]*v+a)]
            assert len(a)==m+1
            c=[p+q for p,q in zip(a,c)]
        x=x*u%m
        if x==1:break
    assert all(z%count==0 for z in c)
    return [z//count for z in c]
def charge(cost,ell,W):
    """Minimum for one independent stratum, full block included."""
    m=len(cost)-1
    assert cost[0]==0
    z=[(j,cost[j])for j in range(1,len(cost))if cost[j]]
    if not z or ell*z[0][0]>W:return 0
    full=sum(c for t,c in z)
    gains=[]
    x=0
    for t,c in z:
        gains.append((t,x));x+=c
        if t+(ell-1)*z[0][0]>W:break
    B=W+1;prev={0:0}
    for _ in range(ell):
        cur={}
        for i,v in prev.items():
            for j,c in gains:
                h=min(B,i+j);cur[h]=min(cur.get(h,full),v+c)
                if h==B:break
        prev=cur
    return min(full,prev.get(B,full))
def parity(cost,ell,W,raw=False):
    m=len(cost)-1;total=sweep=0
    for a in (1,2):
        c=[x if j%2==a%2 and j else 0 for j,x in enumerate(cost)]
        cum=[0]
        for j in range(a,m+1,2):cum.append(cum[-1]+c[j])
        r=max((W-a*ell)//2+1,0);v,b=divmod(r,ell)
        if v+(b>0)<len(cum):u=(ell-b)*cum[v]+(b*cum[v+1] if b else 0)
        else:u=ell*cum[-1]
        assert u==sum(max(0,min((W-ell*j)//2+1,ell))*c[j]for j in range(a,m+1,2))
        sweep+=u;opt=min(u,cum[-1]);total+=opt
        assert opt==charge(c,ell,W),(m,a,ell,W,opt)
    return (total,sweep) if raw else total
def model(m,ell,W,u=1):
    N=[necklace(m,t)for t in range(m+1)]
    D=[stair(m,t)for t in range(m+1)]
    Q=affine(m,u)
    assert Q[0]==1 and all(Q[i]>=Q[i-1]for i in range(1,m//2+1))
    seq,sw=parity(D,ell,W,True);cyc=parity(N,ell,W)
    A=parity(Q,ell,W)
    G=sum(charge(v,ell,W)for v in cycles(m).values())
    assert A<=cyc and G<=cyc<=seq<=sw
    assert 2*cyc>seq or seq==cyc==0
    return dict(n=m*ell,m=m,ell=ell,W=W,stair_sweep=sw,stair_opt=seq,cyclic_parity=cyc,cyclic_exact=G,affine_parity=A,ratio=seq/cyc if cyc else 1)
def brute(limit=11):
    cnt=0
    for m in range(1,limit+1):
        F=(1<<m)|1
        exact={f:[0]*(m+1)for f in cycles(m)}
        U=[x for x in range(1,1<<m)if common(x,F)==1]
        seen={};D=[0]*(m+1)
        for x in range(1,1<<m):
            t=x.bit_count();f=common(x,F)
            seen.setdefault(f,set()).add(x)
            exact[f][t]+=int(rota(x,m)==x)
            D[t]+=all((x&((1<<i)-1)).bit_count()*m<=i*t for i in range(1,m+1))
        assert exact==cycles(m)
        for f,group in seen.items():
            assert {div(mul(f,u),F)[1]for u in U}==group
            assert [sum(x.bit_count()==t for x in group)for t in range(m+1)]==buckets(m)[f]
        assert D[1:]==[stair(m,t)for t in range(1,m+1)]
        for ell in (2,3,4):
            for W in range(0,m*ell+1):
                for f,c in exact.items():
                    costs=[(t,sum(c[:t]))for t in range(1,m+1)if c[t]]
                    b=sum(c)
                    # Direct enumeration for arbitrary monotone thresholds.
                    if ell<4 or m<=8:
                        best=min([b]+[sum(y[1]for y in p)for p in product(costs,repeat=ell)if sum(y[0]for y in p)>W])
                        assert best==charge(c,ell,W)
                        cnt+=1
                for C in (D,[necklace(m,t)for t in range(m+1)]):parity(C,ell,W)
    # Exhaust all query subsets for two short blocks and every threshold.
    for m in range(1,5):
        sets=[[(f,t,i)for t,c in enumerate(v)for i in range(c)]for f,v in cycles(m).items()]
        allq=sum(sets,[]);size=len(allq)
        assert size<=6
        for W in range(2*m+1):
            pairs=[(1<<j)|(1<<(size+k))for j,(f,t,_)in enumerate(allq)for k,(g,s,_)in enumerate(allq)if f==g and t+s<=W]
            minimum=min(x.bit_count()for x in range(1<<(2*size))if all(x&p for p in pairs))
            assert minimum==sum(charge(v,2,W)for v in cycles(m).values())
            cnt+=1
    return cnt
def bounds(limit=104):
    checks=dp=0
    for m in range(1,limit+1):
        C=[necklace(m,t)for t in range(m+1)];D=[stair(m,t)for t in range(m+1)]
        assert D==D[::-1]and C==C[::-1]
        for t in range(1,m):
            b=comb(m,t);d=gcd(m,t)
            assert b<=m*C[t]<=m*D[t] and D[t]*(m-d+1)<=b
            assert (D[t]*(m-d+1)==b)==(d==1 or min(t,m-t)==d)
            assert D[t]<2*C[t]
            if 2*t<m:
                assert m*D[t]<=comb(m,t+1)<=m*C[t+1]
                assert (D[t]==C[t+1])==(m==2*t+1)
            w=[1]+[0]*t
            for i in range(1,m+1):
                for j in range(min(t,i),0,-1):w[j]=w[j]+w[j-1]if j*m<=i*t else 0
            assert w[t]==D[t]
            checks+=1
        if m<=25:
            for ell in range(2,7):
                for W in range(ell*m+1):
                    for z in (C,D):parity(z,ell,W);dp+=2
    return checks,dp
def audit():
    samples=brute()
    print("exhaustive threshold or subset cases",samples,flush=True)
    print("bounds, parity cases",bounds(),flush=True)
    out=[]
    with open('tables/kumar-results.csv')as f:
        for x in csv.DictReader(f):
            n=int(x['n']);m=int(x['k']);ell=n//m
            for W in (int(x['d'])-1,int(x['d'])):
                r=model(m,ell,W,int(x['multiplier']));assert r['stair_sweep']==r['stair_opt']
                print(*r.values(),flush=True);out.append(r)
    with open('tables/kumar-cost.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
if __name__=="__main__":
    audit()
