"""Exponents per compressed coordinate for uniformly random binary codes with repeated columns.
Natural logarithms inside the exponential race. Base two for information and outputs.
"""
from math import log,log2,exp,expm1,fsum
def entropy(p):
    if p<=0 or p>=1:return 0.
    return -p*log2(p)-(1-p)*log2(1-p)
def root(f,a,b):
    # f is increasing across zero
    assert f(a)<=1e-12 and f(b)>=-1.e-12,(a,b,f(a),f(b))
    for _ in range(75):
        v=(a+b)*.5
        if f(v)<0:a=v
        else:b=v
    return (a+b)*.5
def quotas(C,A,R):
    assert len(C)==len(A) and all(t>0 for t in C+A)
    assert 0<R<1 and abs(sum(A)-1)<1.e-10
    rho=1-R
    def prob(t):return [1/(1+2**min(950.,c*t)) for c in C]
    l=root(lambda l:rho-fsum(a*entropy(p)for a,p in zip(A,prob(l))),0.,40/min(C))
    u=[p*a for p,a in zip(prob(l),A)]
    delta=fsum(x*c for c,x in zip(C,u));d=fsum(u)
    z=root(lambda z:fsum(min(a,z*x)for a,x in zip(A,u))-rho,1.,2*rho/d+100)
    b=[min(a,z*x)for a,x in zip(A,u)]
    return dict(delta=delta,count=d,u=u,lam=l,z=z,b=b,quota=[a-y for a,y in zip(A,b)])
def phi(A,u,b):
    if any(v>x+1e-10 for v,x in zip(u,b)):return float("inf")
    return fsum(a*entropy(v/a)-x*entropy(v/x) for a,v,x in zip(A,u,b))
def divergence(x,y):
    if not 0<y<1:raise ValueError((x,y))
    return -entropy(x)-x*log2(y)-(1-x)*log2(1-y)
def race(A,u,R,weights):
    # Conditioning on the time of the first target coordinate gives
    # a one-dimensional convex upper-tail rate. Solve its saddle equations.
    delta=fsum(x*c for x,c in zip(u,weights));w=[a-x for a,x in zip(A,u)]
    def f(t):
        p=[-expm1(-c*t)for c in weights]
        def q(s):return [v/(v+(1-v)*exp(-s))for v in p]
        s=0. if sum(v*a for a,v in zip(w,p))>=R else root(lambda s:sum(v*a for a,v in zip(w,q(s)))-R,0.,65.)
        val=delta*t+R*s-fsum(a*log(1+v*expm1(s))for a,v in zip(w,p))
        der=delta-fsum(a*c*(1-v)*expm1(s)/(1+v*expm1(s))for a,v,c in zip(w,p,weights))
        return der,val/log(2),s,[a*o for a,o in zip(w,q(s))],p
    t=root(lambda t:f(t)[0],1e-9/max(weights),32/min(weights))
    der,v,s,y,p=f(t)
    b=[a-o for a,o in zip(A,y)]
    assert abs(sum(y)-R)<1.e-10 and s>0
    check=phi(A,u,b)+fsum(a*divergence(o/a,z)for a,o,z in zip(A,y,p))
    assert abs(v-check)<1.e-9,(v,check)
    return dict(E=v,y=y,t=t,s=s)
def values(C,A,R):
    l=quotas(C,A,R);u=l['u'];d=l['count']
    opt=phi(A,u,l['b']);raw=race(A,u,R,C);simple=race(A,u,R,[1.]*len(A))
    base=entropy(d)-(1-R)*entropy(d/(1-R))
    assert abs(simple['E']-base)<1e-7
    scale=fsum(a*c for a,c in zip(A,C))
    assert not(len(set(C))>1)or min(base,raw['E'])>opt-1.e-10
    return dict(c=' '.join(map(str,C)),a=' '.join(map(str,A)),R=R,scale=scale,
        delta=l['delta']/scale,weight=d,heavy_support=u[-1],heavy_quota=l['quota'][-1],
        opt=opt,expanded=raw['E'],compressed=base,gap=raw['E']-opt,per_n=(raw['E']-opt)/scale)
def split(R,b):
    d=root(lambda d:entropy(d)-(1-R),0.,.5)
    g=R/2*entropy(b/R)
    assert 0<=b<d and b<=R and d-b<=1-R-g
    return g,entropy(d)-g-(1-R-g)*entropy((d-b)/(1-R-g))
if __name__=="__main__":
    import csv
    rows=[values([1],[1.],.5)]
    for R in [.35,.5,.65]:
        for m in [2,3,4,6,12]:
            for a in [.25,.5,.75]:
                rows.append(values([1,m],[1-a,a],R))
        rows.append(values([1,2,4],[.4,.3,.3],R))
    print("Fixed order and split order at R=1/2",split(.5,0),split(.5,.0092))
    print("Examples per compressed bit, rate K/N = 1/2, half of representatives repeated")
    print("c     d/n     u_c    quota  optimum expanded compressed gap   gap/n")
    for v in rows:
        if v['R']==.5 and v['a']=='0.5 0.5':
            print(v['c'],*[round(v[k],7)for k in('delta','heavy_support','heavy_quota','opt','expanded','compressed','gap','per_n')])
    with open("tables/costrate.csv","w",newline="")as f:
        out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
