"""Formula values and a small illustration. No new trajectories are produced."""
from math import log2, exp, comb, isclose
from pathlib import Path
import csv, io, zipfile


def h(x):
    assert 0<=x<=1
    return -x*log2(x)-(1-x)*log2(1-x) if 0<x<1 else 0.


def inv_h(y):
    if y==0:
        return 0.
    lo,hi=0.,.5
    for _ in range(70):
        mid=(lo+hi)/2
        if h(mid)<y:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def hp(x):
    return log2((1-x)/x)


delta=inv_h(.5)
q=delta/.5
theta=-log2(1-q)


def a(p):
    return h(2*p)*.25


def f(p,s):
    return (.5-s)*(1-h((delta-p)/(.5-s)))


def Fprime(p):
    qp=(delta-p)/(.5-a(p))
    return hp(qp)-.5*hp(2*p)*(1+log2(1-qp))


def optimum():
    l,r=0.,delta
    for _ in range(65):
        p=(l+r)*.5
        if Fprime(p)<0:
            l=p
        else:
            r=p
    return (l+r)*.5


def curve():
    p0=optimum()
    m0=.5*a(p0)
    result=[]
    for mu in (0.,.001,.005,.010,.015,m0,.020):
        p=.5*inv_h(8*mu) if mu<m0 else p0
        result.append(dict(mu=mu,p=p,a=a(p),E=f(p,a(p))))
        assert a(p)<=2*mu+1e-14
        for j in range(201):
            u=j*delta/200
            assert f(u,min(a(u),2*mu))>=f(p,a(p))-1e-12
    assert abs(Fprime(p0))<1e-12
    assert abs(f(p0,a(p0))-.1154678644912963)<1e-14
    return result


def rates():
    rows=[]
    for R in (.025,.1,1/3,.4,.5,.6,2/3,.9,.97):
        alpha=1-R
        d=inv_h(alpha)
        def v(x):
            return R*.5*h(x/R)
        def loss(x,s):
            return (alpha-s)*(1-h((d-x)/(alpha-s)))
        def derivative(x):
            qx=(d-x)/(alpha-v(x))
            return hp(qx)-.5*hp(x/R)*(1+log2(1-qx))
        l,r=0.,min(d,R*.5)
        for _ in range(65):
            p=(l+r)/2
            if derivative(p)<0:
                l=p
            else:
                r=p
        opt=(l+r)/2
        saturated=loss(opt,v(opt))
        E=loss(0.,0.)
        assert abs(derivative(opt))<1e-10
        assert 0<saturated<E
        for j in range(201):
            p=min(d,R)*(j/200)
            assert 2*v(p)+alpha*h((d-p)/alpha)<=alpha+2e-13
            assert (d-p)/(alpha-v(p))<.5
            for mu in (0.,v(opt)/4,v(opt)/2,1.):
                x=opt if 2*mu>=v(opt) else R*inv_h(4*mu/R)
                assert loss(p,min(v(p),2*mu))>=loss(x,v(x))-2e-13
        rows.append(dict(rho=R,distance=d,p=opt,E0=E,full_time=saturated,
                         four_memory=v(opt)/2,two_memory=v(opt)))
    return rows


def poisson_cap(z,g):
    # E[min(Z,g)] = g - sum_{i<g} (g-i) P(Z=i).
    prob=exp(-z)
    loss=0.
    cdf=0.
    for j in range(g):
        cdf+=prob
        loss+=(g-j)*prob
        prob*=z/(j+1)
    return g-loss,cdf


def bin_cdf(t,r):
    return sum(comb(r,i) for i in range(t+1))/2**r


def hyper(r,t,ell,tau):
    return sum(comb(t,i)*comb(r-t,ell-i) for i in range(tau+1))/comb(r,ell)


def finite_example(archive=None):
    # Available cost estimates are secondary controls only.
    if archive is None:
        archive=Path(__file__).resolve().parents[1]/'linear-bounds.zip'
    with zipfile.ZipFile(archive) as ar:
        with zipfile.ZipFile(io.BytesIO(ar.read('area600-research.zip'))) as inner:
            costs=list(csv.DictReader(io.StringIO(inner.read('review/capacity-example.csv').decode())))
    results=[]
    k=r=600
    L=comb(k//2,2)
    j=225
    for row in costs:
        b=int(row['b'])
        g=16
        N=1<<b
        z=L/N
        mg,cdf=poisson_cap(z,g)
        eta=mg/z
        pkey=comb(r-j+4,b)/comb(r,b)
        passfilter=hyper(r-b,j-4,48,15)
        ret=eta*pkey*passfilter
        assert abs(mg-float(row['per_key']))<1e-9
        results.append(dict(b=b,g=g,S=N*g,expected_M=L*mg,
                         expected_full=L*mg*bin_cdf(15,48),
                         eta=eta,zero_key=pkey,filter_if_target=passfilter,
                         retain_after_split=ret,
                         archived_cost_ms=float(row['cost_ms']),
                         relative_rate_per_sec=1000*ret/float(row['cost_ms'])))
    return results


def elementary_cost():
    # Dimensionless, exact operation weights are a choice of the model, not a fit.
    # k=600 used only for discretizing the asymptotic ratio L/N.
    L=comb(300,2)
    rows=[]
    for Smax in [8192,32768,65536,131072,262144]:
        options=[]
        for g in (1,4,16):
            for b in range(1,20):
                N=1<<b
                if N*g>Smax:
                    continue
                z=L/N
                mg,_=poisson_cap(z,g)
                J=(2+1/z+mg)/(z**(theta-1)*mg)
                options.append((J,b,g))
        J,b,g=min(options)
        rows.append(dict(Smax=Smax,b=b,g=g,S=g*2**b,J=J))
    return rows


def parameter_tests():
    for z in (.2,.8,1,4,10,24):
        for g in (1,2,4,16):
            v,d=poisson_cap(z,g)
            eps=1e-5
            diff=(poisson_cap(z+eps,g)[0]-poisson_cap(z-eps,g)[0])/(2*eps)
            assert abs(diff-d)<2e-8
            assert g*z/(g+1+z)<=v+1e-12 and v<=min(g,z)+1e-12
    l,r=.001,10.
    for _ in range(65):
        z=(l+r)/2
        if z/(exp(z)-1)>1-theta:
            l=z
        else:
            r=z
    assert isclose(l/(exp(l)-1),1-theta,abs_tol=1e-12)
    return dict(z_when_time_constant=l,S_div_L=1/l)


def run():
    return dict(memory_curve=curve(),tests=parameter_tests(),
                example=finite_example(),unit_cost=elementary_cost())


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

