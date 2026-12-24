"""Numerical evaluation of Dumer, Kovalev, Pryadko (17)-(25), (29).
The roots are numerical, not certified thresholds. No code sampling.
"""
from math import comb,log2
from rates import h,solve

def parameters(l,m):
    # F(t) = ((1+t)^m+(1-t)^m)/2
    coeff=[comb(m,i) for i in range(0,m+1,2)]
    def evaluation(t):
        f=0;g=0
        for i,c in reversed(list(enumerate(coeff))):
            f=f*t*t+c
            g=g*t*t+(2*i)*c
        u=g/(m*f)
        q=l/m*(log2(f)-u*m*log2(t))-l*h(u)
        return u,q
    def spectrum(t):
        u,q=evaluation(t)
        return h(u)+q
    td=solve(spectrum,0,1e-5,1)
    d=evaluation(td)[0]
    # At a nonzero interior stationary point of q(u)+theta*h(u/theta),
    # theta = u(1+(t(1-u)/u)^l). Solve for the zero at the tangency.
    def stat(t):
        u,q=evaluation(t)
        theta=u*(1+(t*(1-u)/u)**l)
        return theta,q+theta*h(u/theta)
    brackets=[]
    last=td
    for j in range(1,301):
        x=td+(1-td)*j/300
        if stat(x)[1]*stat(last)[1]<0:brackets.append((last,x))
        last=x
    roots=[solve(lambda t:stat(t)[1],0,a,b) for a,b in brackets]
    if not roots: raise ArithmeticError((l,m,td))
    theta,t=min((stat(t)[0],t) for t in roots)
    u,q=evaluation(t)
    # Independent grid test checks the side of contact in the nonzero range.
    for i in range(1001):
        beta,z=evaluation(td+(1-td)*i/1000)
        if beta<=theta:
            assert z+theta*h(beta/theta)<1e-9
    assert 0<d<u<theta<1 and abs(q+theta*h(u/theta))<1e-11
    return (1-l/m,d,theta,h(d)-theta*h(d/theta))
if __name__=='__main__':
    print(' l m   R_des        delta       theta     F_CS')
    for l in (3,4):
        for m in [6,8,10,11,12,13,14,15,16,18,20,22,24]:
            print('%2d %2d'% (l,m), *['%.9f'%v for v in parameters(l,m)])
