"""Closed forms and small finite checks. Standard Python 3.10+."""
from math import log2,log,exp,comb,sqrt,log1p,fsum
from fractions import Fraction as F
from statistics import mean
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from csv import DictReader

def require(b):
    if not b: raise ArithmeticError("failed check")
def h(x):return -x*log2(x)-(1-x)*log2(1-x) if 0<x<1 else 0.
def root(f,v,l,r):
    for _ in range(70):
        m=(l+r)/2
        if f(m)<v:l=m
        else:r=m
    return (l+r)/2
def D(u,q):return .5*(h(2*u*q)+h(2*u*(1-q))-h(2*u))
def E(u):return .5*(1-h(2*u))
d=root(h,.5,0.,.5)
def I(q):return E(d)-D(d,q)
def necessary(w,u):return root(lambda q:-D(u,q),-E(w),.5,1.)
def j0(n):
    return next(j for j in range(n//2+1) if comb(n,j)>=2**(n//2))
@lru_cache(maxsize=4500)
def C(n,k):return comb(n,k) if 0<=k<=n else 0
def geom(n,w,t,m,s=4):
    r=n//2
    return F(sum(C(t,i)*C(w-t,s-i)*C(r-t,m-t+i)*C(r-w+t,r-m-w+t+s-i)
                 for i in range(s+1)),C(r,m)**2)
def base(n,w,s=4):return F(C(n//2,s)*C(n//2,w-s),C(n,w))
def centered(n,w,t,m,s=4):
    r=n//2
    return sum(F(C(t,i)*C(w-t,s-i),C(w,s))*F(C(r-t,m-t+i)*C(r-w+t,r-m-w+t+s-i),C(n-w,r-w+s)) for i in range(s+1))/F(C(r,m)**2,C(n,r))
def bindex(n,w,t):return (n*t+w)//(2*w)
def delta_noise(n,j,L):
    M=comb(n,j);r=n//2
    p=L/(n*r)
    psi=r*log1p(exp(2*j*log1p(-2*p)))
    shape=exp((psi-log(M))*.5)*sqrt(-__import__('math').expm1(-psi))
    return (n-j)/(4*j*(n-1)) + n/(4*j)*shape, min(1,0.5+shape/4)

def main():
    print("delta %.12f E0 %.12f G(4096)=%.6f"%(d,E(d),2**(.005*4096)))
    print("edge needed for exponent or factors in leading term only")
    for gain in (.005,1/4096,log2(10)/4096,log2(100)/4096):
        q=root(I,gain,.5,1.)
        require(abs(I(q)-gain)<1e-12)
        print("%.10f %.10f"%(gain,q))
    print("w/n  E(w)   qmin for d, qmin for w")
    for w in (.18,.20,876/4080,.215,.218,.219):
        print(*("%.9f"%v for v in (w,E(w),necessary(w,d),necessary(w,w))))
    n=4096;r=n//2;w=j0(n)
    P=base(n,w)
    print("n, weight, log2 base, base",n,w,log2(P),float(P))
    print("t  q   m   G(q)    G(.55)  G(.62)")
    for t in (227,232,236,238,240,249,250,272,279,280,281):
        m=bindex(n,w,t)
        row=[float(geom(n,w,t,i)/P) for i in (m,round(r*.55),round(r*.62))]
        require(geom(n,w,t,m)/P==centered(n,w,t,m))
        print(t,"%.5f"%(t/w),m,*["%.9g"%g for g in row])
    for N in (1024,2048,4080,4096):
        j=j0(N)
        print("n/j0",N,j)
        for t in range(j-2,j+2):
            lam=C(N,t)/2**(N//2)
            other=(sum(C(N,k)for k in range(1,t+1))-1)/2**(N//2)
            print(" weight %d lambda %.7f Pr(unique minimum) >= %.7f"%(t,lam,max(0,1-other)))
    for L in (32,64,80,100,128):
        v,acc=delta_noise(n,w,L)
        print("noise expected %.1f: E squared <= %.8g, chance 0.617894 <= %.8g, accuracy <= %.9g"%(L,v,min(1,v/(.617894-.5)**2),acc))
    print("fixed quota .55, exact distribution in simulated source, no rank")
    # Fisher's noncentral hypergeometric family. Set the MEAN, not the mode.
    tvals=list(range(w+1))
    logcount=[log(C(r,t))+log(C(r,w-t)) for t in tvals]
    def dist(z):
        a=[s+z*t for t,s in zip(tvals,logcount)]
        p=[exp(x-max(a)) for x in a]
        u=fsum(p)
        return [x/u for x in p]
    def recall(z):return fsum(t*p for t,p in zip(tvals,dist(z)))/w
    gains=[float(geom(n,w,t,round(.55*r))/P) for t in tvals]
    for q in (.50,.52,.53,.54,.55,.56,.57,.58,.60):
        z=root(recall,q,-1.,2.)
        p=dist(z);mixed=[.5+.5*g for g in gains]
        avg=fsum(a*b for a,b in zip(p,mixed))
        ratio=fsum(a/b for a,b in zip(p,mixed))
        if q==.5:require(abs(avg-1)<1e-10)
        print("%.2f mean_gain=%.6g speed_fixed=%.6f frac_gain_gt1=%.6f"%(q,avg,1/ratio,fsum(a for a,g in zip(p,gains) if g>1)))
    trials=0
    for n in (6,8,10):
        r=n//2
        groups=[set(B) for B in combinations(range(n),r)]
        for w in range(1,r+1):
            for t in range(w+1):
                x=set(range(t))|set(range(r,r+w-t))
                for s in range(1,min(3,w)+1):
                    for m in range(r+1):
                        sub=[B for B in groups if len(B&set(range(r)))==m]
                        require(F(sum(len(x-B)==s for B in sub),len(sub))==geom(n,w,t,m,s))
                        require(geom(n,w,t,m,s)/base(n,w,s)==centered(n,w,t,m,s))
                        trials+=1
    print("explicit formula checks",trials)
    path=Path(__file__).with_name("history.csv")
    if path.exists():
        data=list(DictReader(path.open()))
        rows=[a for a in data if a["n"]=="4080" and a["k"]=="2040"]
        require(len(rows)==6)
        for key in ("Linear_5s","Sisyphus_5s","Linear_600s","Sisyphus_600s"):
            vals=[int(a[key]) for a in rows]
            print(key,vals, "mean=%.6f frac=%.8f"%(mean(vals),mean(vals)/4080))

if __name__=="__main__":main()
