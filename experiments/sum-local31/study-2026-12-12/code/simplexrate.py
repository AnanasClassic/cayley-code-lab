"""Asymptotic information-set exponents in binary subcodes of a direct sum of simplex blocks.
A class is (binary dimension p, repetition c, fraction of blocks a).
All rates below are per block unless converted explicitly. Pure standard-library Python.
"""
from functools import lru_cache
from math import exp,expm1,log,log2,fsum,comb
from costrate import root,entropy
def alph(p):return (1<<p)-1
def maxp(p):return 1.-2.**(-p)
def wh(p,c):return c*(1<<(p-1))
def info(p,v):return entropy(v)+v*log2(alph(p))
def law(A,R):
    assert all(1<=p<=8 and c>=1 and a>0 for p,c,a in A)
    assert abs(sum(a for _,_,a in A)-1)<1e-10 and 0<R<1
    m=sum(p*a for p,c,a in A)
    n=sum(alph(p)*c*a for p,c,a in A)
    k=m*R;r=m-k
    def prob(l):return [alph(p)/(alph(p)+2.**min(950.,l*wh(p,c))) for p,c,_ in A]
    lam=root(lambda l:r-fsum(a*info(p,v)for (p,c,a),v in zip(A,prob(l))),0.,48.)
    x=prob(lam);u=[v*a for (p,c,a),v in zip(A,x)]
    def leave(w):
        return [min(a,v/(-expm1(-w*p*log(2))))for (p,c,a),v in zip(A,u)]
    mu=root(lambda w:r-sum(t*p for (p,c,a),t in zip(A,leave(w))),1.e-13,1.)
    b=leave(mu)
    z=[v/(alph(p)*(t-v))for (p,c,_),v,t in zip(A,u,b)]
    Q=[a-t for (_,_,a),t in zip(A,b)]
    D=fsum(wh(p,c)*v for (p,c,_),v in zip(A,u))
    E=fsum(a*entropy(v/a)-t*entropy(v/t) for (_,_,a),v,t in zip(A,u,b))
    # Supporting line for all affine spaces of codimension K.
    dual=r*mu
    for (p,c,a),v,t,y in zip(A,u,b,z):
        assert 0<y<1 and t-v>0
        coef=log2(1+alph(p)*y)/p
        assert coef>=mu-1e-8 and (abs(t-a)<1.e-8 or abs(coef-mu)<1.e-8)
        dual+=p*a*max(0.,coef-mu)-v*log2(y)
    assert abs((r-E)-dual)<1.e-7
    return dict(m=m,n=n,k=k,r=r,x=x,u=u,b=b,q=Q,z=z,mu=mu,lam=lam,
                distance=D/n,delta=D,nonzero=sum(u),E=E)
@lru_cache(None)
def rank_counts(p):
    # Number of subsets of the 2^p-1 points with a given size and rank.
    A=alph(p);T=[[0]*(A+1)for _ in range(p+1)]
    T[0][0]=1
    for j in range(1,A+1):
        for d in range(p+1):
            t=T[d][j-1]*max(0,alph(d)-(j-1))
            if d:t+=T[d-1][j-1]*((1<<p)-(1<<(d-1)))
            assert t%j==0
            T[d][j]=t//j
        assert sum(r[j]for r in T)==comb(A,j)
    return [[(j,log(t)) for j,t in enumerate(row)if t]for row in T]
def lse(x):
    m=max(x);return m+log(fsum(exp(v-m)for v in x))
def logranks(p,t):
    a=log(-expm1(-t))
    L=[lse([s+j*a-(alph(p)-j)*t for j,s in row])for row in rank_counts(p)]
    assert abs(lse(L))<1e-8
    return L
def race(A,R,priority=None):
    """First K locally independent columns. Rates are per distinct point."""
    d=law(A,R);u=d['u'];k=d['k']
    rates=priority if priority is not None else [c for p,c,a in A]
    assert len(rates)==len(A)and min(rates)>0
    delta=sum(v*w*(1<<(p-1))for (p,c,a),v,w in zip(A,u,rates))
    spec=[]
    for (p,c,a),v,w in zip(A,u,rates):
        spec.append((p,w,a-v))
        if p>1:spec.append((p-1,w,v))
    def solve(t):
        logq=[logranks(p,w*t)for p,w,a in spec]
        def tilt(s,L):
            f=[v+i*s for i,v in enumerate(L)];z=lse(f)
            w=[exp(v-z)for v in f]
            return z,sum(i*v for i,v in enumerate(w)),sum((1<<i)*v for i,v in enumerate(w))
        def mean(s):
            return sum(a*tilt(s,L)[1]for L,(p,w,a)in zip(logq,spec))
        s=0. if mean(0.)>=k else root(lambda s:mean(s)-k,0.,72.)
        val=delta*t+k*s;der=delta
        for L,(p,w,a) in zip(logq,spec):
            z,_,v=tilt(s,L);val-=a*z
            # log M'(s,t) = (exp(s)-1) w E_s [2^p-2^rank]
            der-=a*w*expm1(s)*((1<<p)-v)
        return der,val/log(2),s
    t=root(lambda t:solve(t)[0],1.e-8/max(rates),40/min(rates))
    grad,E,s=solve(t)
    assert s>0 and abs(grad)<1.e-7*sum(rates)and E>=d['E']-1.e-8
    return dict(E=E,t=t,s=s)
def values(name,A,R):
    D=law(A,R);U=race(A,R);V=race(A,R,[1.]*len(A)) if len(A)>1 else U
    return dict(case=name,R=R,m=D['m'],n=D['n'],rate=D['k']/D['n'],distance=D['distance'],
        nonzero=D['nonzero'],opt=D['E'],greedy=U['E'],representative=V['E'],
        delta=U['E']-D['E'],unit=D['E']/D['n'],baseline=U['E']/D['n'],time=U['t'],s=U['s'])
if __name__=="__main__":
    import csv,costrate
    rows=[]
    for R in [.35,.50,.65]:
        for p in (1,2,3,4,5):rows.append(values(f'S{p}',[(p,1,1.)],R))
        for c in (2,3,4,6,12):
            q=values(f'P{c}',[(1,1,.5),(1,c,.5)],R);rows.append(q)
            b=costrate.values([1,c],[.5,.5],R)
            for x,y in [('opt','opt'),('greedy','expanded'),('representative','compressed')]:assert abs(q[x]-b[y])<1e-8
        rows.append(values('S12',[(1,1,.5),(2,1,.5)],R))
        rows.append(values('S23',[(2,1,.65),(3,1,.35)],R))
        rows.append(values('S123',[(1,1,.4),(1,3,.2),(2,1,.25),(3,1,.15)],R))
    with open('tables/simplexrate.csv','w',newline='')as f:
        out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
    print("case rate d/n nonzero opt greedy gap per-bit old-per-bit")
    for d in rows:
        if d['R']==.5:print(d['case'],*[f"{d[k]:.7f}"for k in('rate','distance','nonzero','opt','greedy','delta','unit','baseline')])
