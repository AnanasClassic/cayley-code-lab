"""Рациональная проверка показателей. Python 3.10+, запуск без -O."""
from fractions import Fraction as Q

# Интервалы замкнуты, округление всегда наружу.
def fl(x):
    return Q((x * 10**34).__floor__(), 10**34)


class I:
    def __init__(self,l,r=None):
        if isinstance(l,I):
            self.l,self.r=l.l,l.r
        else:
            self.l=Q(l)
            self.r=self.l if r is None else Q(r)
        assert self.l<=self.r
    def __neg__(self):return I(-self.r,-self.l)
    def __add__(self,b):
        b=I(b)
        return I(self.l+b.l,self.r+b.r)
    __radd__=__add__
    def __sub__(self,b):return self+(-I(b))
    def __rsub__(self,b):return I(b)+(-self)
    def __mul__(self,b):
        b=I(b)
        z=[x*y for x in (self.l,self.r) for y in (b.l,b.r)]
        return I(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=I(b)
        assert b.l>0
        return self*I(1/b.r,1/b.l)
    def __rtruediv__(self,b):return I(b)/self
    def __str__(self):
        m=10**14
        a=(self.l*m).__floor__()
        b=(self.r*m).__ceil__()
        def show(j):
            assert j>=0
            return '%d.%014d'%(j//m,j%m)
        return '['+show(a)+', '+show(b)+']'


def lnunit(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    terms=36
    main=2*sum(z**i/i for i in range(1,2*terms,2))
    tail=2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return I(fl(main),-fl(-main-tail))


ln2=lnunit(Q(2))


def logpt(x):
    assert x>0
    e=0
    while x>2:
        x/=2
        e+=1
    while x<1:
        x*=2
        e-=1
    y=lnunit(x)/ln2+e
    return I(fl(y.l),-fl(-y.r))


def lg(x):
    x=I(x)
    return I(logpt(x.l).l,logpt(x.r).r)


def h(x):
    x=I(x)
    assert 0<x.l<=x.r<1
    return -x*lg(x)-(1-x)*lg(1-x)


def main():
    D=I('.11002786443835954','.11002786443835956')
    assert h(D.l).r<Q('0.5')<h(D.r).l
    E0=(1-h(2*D))/2
    p=I('0.000009')
    radius=I('0.492464')
    q=2*(D-p)
    a=h(p)/2
    far=(1-h(radius))/2
    loss=(h(radius)-q-(1-q)*h((radius-q/2)/(1-q)))/2
    gate=(1-h(2*p)-h(q))/2
    walk=gate+a+loss-p
    time=walk+a/2
    assert q.r<2*radius.l and a.r<far.l
    assert Q('.119863963602')<time.l<time.r<Q('.119863963603')
    assert time.r<Q('.119865')<E0.l
    for k,x in [('delta',D),('E0',E0),('q',q),('a',a),('far',far),('far-a',far-a),
                ('loss',loss),('gate',gate),('trials',walk),('E',time),('E0-E',E0-time)]:
        print(k,x)
    q0=2*D
    eta=I('0.0002')
    c=I('0.25')-(1+eta)*q0/(2*(1-q0))
    hp=lg((1-q0)/q0)
    assert c.l>0
    p_lo,p_hi=I('.0000089912'),I('.0000089913')
    assert (-lg(p_hi)).r<(hp/c).l and (hp/c).r<(-lg(p_lo)).l
    dcrit=I('.2892502642926406','.2892502642926409')
    assert h(dcrit.l).l>3*dcrit.l and h(dcrit.r).r<3*dcrit.r
    print('c (eta=0.0002)',c)
    print('leading optimal p',I(p_lo.l,p_hi.r))
    print('critical rate, small p limit',1-3*dcrit)
    for t,b,z in [(2,'0.181191281','1.301232439'),(3,'0.150938103','1.158358131')]:
        G=1+(1+Q(b))*((1+Q(z))**t-1)/2
        beta=t+(t*lg(z))/2+D*lg(b)-lg(G)
        assert beta.l>t*E0.r
        print('beta'+str(t),beta)
        if t==2:B2=beta
        else:B3=beta
    fmin=h(I('.228'))-h(I('.456'))/2
    assert fmin.l+B2.l>B3.r and 3*fmin.l>B3.r
    print('gamma for weights >= 0.228n',B3)
    # Самостоятельная проверка параметров специального типа четвёрок.
    zl,zu=Q('1.08380244064900'),Q('1.08380244064903')
    def d4(z):
        v=(1+z)**3*(z-1)
        b=(1-v)/(1+v)
        M=(1+z)**4-1
        return b*M/(2+(1+b)*M)
    assert d4(zl)>D.r and d4(zu)<D.l
    z=I(zl,zu)
    u=z/(2+z)
    Z0=1+6*u*u+u*u*u*u
    Z1=4*u+4*u*u*u
    w=(I('.5')-u)/(1-u)
    h0=(3*u*u+u*u*u*u)/Z0
    h1=(u+3*u*u*u)/Z1
    J=(1-D)*lg(Z0)+D*lg(Z1)-4*w*lg(u)
    H1=(1-D)*h(h0)+D*h(h1)
    f=h(w)-h(2*w)/2
    aux=(1+z)*(1+z)*(1+z)*(z-1)
    a0=(1-aux)/(1+aux)
    M=(1+z)*(1+z)*(1+z)*(1+z)-1
    G4=1+(1+a0)*M/2
    sigma=(4+2*lg(z)+D*lg(a0)-lg(G4))/4
    sigma_alt=f-(J-I('1.5'))/4
    assert max(sigma.l,sigma_alt.l)<min(sigma.r,sigma_alt.r)
    gamma=1+3*f-J+H1
    assert sigma.r<E0.l and gamma.l>3*sigma.r
    mean=(1-D)*h0+D*h1
    assert max(mean.l,w.l)<min(mean.r,w.r)
    assert gamma.r<min(f.l+B2.l,3*f.l)
    assert gamma.l>Q('.4323473726')
    for k,x in [('omega',w),('J',J),('K1',H1),('sigma*',sigma),('gamma*',gamma),
                ('Tmin*',gamma-2*sigma),('mu_min*',gamma-3*sigma),
                ('mu_min generic',3*E0-3*sigma),('Tmin generic',3*E0-2*sigma)]:
        print(k,x)
    print('All strict comparisons certified by rational arithmetic.')


if __name__=='__main__':
    main()
