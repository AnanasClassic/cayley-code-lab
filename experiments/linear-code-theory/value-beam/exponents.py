"""Finite values, entropy and safe upper bounds from the note. Python 3.10+."""
from math import log2, log, comb
def h(x):
    assert -1e-10<=x<=1+1e-10
    return -x*log2(x)-(1-x)*log2(1-x) if 0<x<1 else 0
def invh(v):
    if v==1:return .5
    lo,hi=0,.5
    for _ in range(70):
        x=(lo+hi)/2
        if h(x)<v:lo=x
        else:hi=x
    return (lo+hi)/2
delta=invh(.5)
e0=(1-h(2*delta))/2
q=invh(2*e0)/2
mu=delta/2
def rate(t):return .5*h(2*t)
def E(x):return .5-rate(x)-rate(delta-x)
def b(t):
    x=min(t,mu)
    return x+.5*invh(1-h(2*x))
def union(t,g,m=mu,f=delta):
    return rate(t)+(.5+m)*h((f+g-t)/(.5+m))
if __name__=='__main__':
    print('delta,E0,rho,max short-label radius',delta,e0,q,invh(.5-e0))
    print('x   label-cost   B/n    E-split   max extra exponent   count for union(g=.01)')
    for t in (0,.001,.005,.01,q,.03,.04,mu):
        print(' '.join('%.10f'%v for v in [t,rate(t),b(t),E(t),e0-E(t),union(t,.01)]))
    # A conservative bound and its verification with exact rational arithmetic.
    # .11002<delta<.11003, q<.01973, hence choose f=.11004,m=.05503 for the proof.
    def ent(a,b):
        # 2^(b*h(a/b)), as a fraction
        return b**b, a**a*(b-a)**(b-a)
    def less(c,*args):
        from math import prod
        return prod(x for x,y in args)<(prod(y for x,y in args)<<c)
    assert less(50000,ent(11002,100000)) and not less(50000,ent(11003,100000))
    assert not less(50000,ent(1973,50000),ent(11002,50000))
    assert less(49900,ent(1973,50000),ent(11004+1000-1973,55503))
    print('safe count',union(.01973,.01,.05503,.11004),'(exact comparisons OK)')
    print('labels, J=99',[(t,comb(99,t),sum(comb(99,i) for i in range(t+1))) for t in range(6)])
    print('cost 20 anchors B0 B1 B2 context-TD-417 context-TD-923')
    print(20*1.26,20*1.17,20*2.07,103.35+20*2.91,102.24+20*2.88)
    print('uniform V tail threshold, beta',invh(.5-e0))
    for L in (20,100,225):
        print('L',L,'geometric-mean conditional survival needed if sigma<.005 at n4096',2**(-.005*4096/L))
    print('C z exponent')
    for c in [1,6,7,8,16,32,64,96]:
        lo,hi=0,2*delta/(1-2*delta)
        for _ in range(80):
            z=(lo+hi)/2
            if z*(1+z)**(c-1)>1:hi=z
            else:lo=z
        print(c,'%.10f %.10f'%(z,.5-.5*log2(1+z)+delta*log2(z)))
    print('C=6 factor',2*delta/(1-2*delta)**6)
