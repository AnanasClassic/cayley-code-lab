"""Exact integer checks. The C++ histogram contains all unordered pairs, with repetition."""
from math import comb
from fractions import Fraction as Q
from pathlib import Path
import collections,sys,random
def disjoint(r,h,f,config=False):
    a=r-h;F=[f(i)for i in range(a+2)]
    base=sum(comb(a,u)*(F[u]+F[u+1])for u in range(a+1))
    v=[sum(comb(j,k)*comb(a-j,l)*(F[k+l]-F[k+l+1])for k in range(1,j+1,2)for l in range(a-j+1))for j in range(a+1)]
    z,i,j=max((v[j]-v[i],i,j)for j in range(a+1)for i in range(max(0,j-h+1),min(a+1,j+h)))
    return (base+z,i,j)if config else base+z
def bernoulli(r,h,p):
    q=1-p;rho=q-p
    D=q**h+q**(h-1)*(1-rho**min(h,r-h+1))/2
    P=q**(h-1)
    I=2*q**h-q**min(r,2*h)
    return P,D,I,max(D,I)
def gauss(n,d):
    a=1
    for i in range(d):a*=2**n-2**i
    for i in range(d):a//=2**d-2**i
    return a
def read(path):
    G=collections.defaultdict(list)
    for row in Path(path).read_text().splitlines():
        r,h,dis,*v=map(int,row.split())
        assert len(v)==r+1 and dis in (0,1)
        tot=sum(v);u=r-h;lost=(2<<u)-tot
        assert (dis and lost==0)or(not dis and lost>0 and (lost&(lost-1))==0)
        G[r,h].append((dis,v))
    return G
def check(path,log=None):
    G=read(path);assert set(G)=={(r,h)for r in range(1,7)for h in range(1,r+1)}
    checks=pairs=loops=0;rand=random.Random(74142)
    if log is not None:
        for t in Path(log).read_text().splitlines():
            if t.startswith('pairs'):
                _,r,h,count,d,other,T=t.split();r=int(r);h=int(h)
                m=gauss(r,h)*(1<<h)
                assert m==int(count)and int(d)+int(other)==comb(m+1,2)and int(T)==len(G[r,h])
                pairs+=int(d)+int(other)
            elif t.startswith('flags'):
                assert t.endswith(' OK');loops+=int(t.split()[-2])
        assert loops==4*315*(1<<16)and pairs==sum(comb(1+gauss(r,h)*(1<<h),2)for r,h in G)
        print('unordered pairs with repetition',pairs,'flag checks',loops)
    for (r,h),v in sorted(G.items()):
        def extreme(weights):
            nonlocal checks
            u=[(sum(a*b for a,b in zip(w,weights)),d)for d,w in v]
            D=max(t for t,d in u if d);A=max(u)[0]
            assert D==disjoint(r,h,weights.__getitem__)
            def volume(a):return sum(comb(a,t)*weights[t]for t in range(a+1))
            I=2*volume(r-h)-volume(max(0,r-2*h))
            assert I==max(t for t,d in u if not d)
            assert A==max(I,D)
            checks+=1
            return D,A
        for w in range(r+1):extreme([int(t<=w)for t in range(r+1)])
        for _ in range(24):extreme(sorted([rand.randrange(4000)for t in range(r+1)],reverse=True))
        for i in range(26):
            p=Q(i,50)
            D,A=extreme([i**t*(50-i)**(r-t)for t in range(r+1)])
            _,a,_,b=bernoulli(r,h,p)
            assert D==50**r*a and A==50**r*b,(r,h,p,a,b,D,A)
    print('profiles',sum(len(v)for v in G.values()),'radial tests',checks,'incl Bernoulli pairs of optima',26*len(G))
    for h in (1,2,3,4,8,10,12):
        print('p=.2 h=',h,'parallel, disjoint, coordinate, union',*[round(float(x),8)for x in bernoulli(20,h,Q(1,5))])
if __name__=="__main__":
    check(*sys.argv[1:])
