"""Outward rational interval bounds. No transcendental library is needed for certificates."""
from fractions import Fraction as Q
from functools import lru_cache
from math import floor,ceil
import json

BASE=10**29
N_TERMS=36


def rounded_down(x):
    return Q(floor(x*BASE),BASE)


def rounded_up(x):
    return Q(ceil(x*BASE),BASE)


class I:
    def __init__(self,a,b=None):
        if isinstance(a,I):
            self.l,self.r=a.l,a.r
        else:
            self.l=rounded_down(Q(a))
            self.r=rounded_up(Q(a if b is None else b))
        assert self.l<=self.r
    def __neg__(self):
        return I(-self.r,-self.l)
    def __add__(self,y):
        y=I(y)
        return I(self.l+y.l,self.r+y.r)
    __radd__=__add__
    def __sub__(self,y):
        return self+(-I(y))
    def __rsub__(self,y):
        return I(y)-self
    def __mul__(self,y):
        y=I(y)
        candidates=[x*z for x in (self.l,self.r) for z in (y.l,y.r)]
        return I(min(candidates),max(candidates))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I(y)
        assert y.l*y.r>0
        return self*I(1/y.r,1/y.l)
    def __rtruediv__(self,y):
        return I(y)/self
    def bounds(self,places=21):
        def render(u):
            v=abs(u)
            return ('-' if u<0 else '')+str(v//10**places)+'.'+str(v%10**places).zfill(places)
        return [render(floor(self.l*10**places)),render(ceil(self.r*10**places))]


def ln_series(x):
    assert Q(1)<=x<=2
    z=I((x-1)/(x+1))
    u=z*z
    term=z
    a=I(0)
    for i in range(N_TERMS):
        a+=2*term/(2*i+1)
        term=term*u
    rem=2*term/((2*N_TERMS+1)*(1-u))
    return I(a.l,(a+rem).r)


ln2=ln_series(Q(2))


@lru_cache(None)
def log_point(x):
    assert x>0
    j=0
    while x<1:
        x*=2
        j-=1
    while x>=2:
        x/=2
        j+=1
    return j+ln_series(x)/ln2


def lg(x):
    x=I(x)
    return I(log_point(x.l).l,log_point(x.r).r)


def h(x):
    if x.l==x.r==0:
        return I(0)
    return -x*lg(x)-(1-x)*lg(1-x)


def hp(x):
    return lg((1-x)/x)


def a(p):
    return h(2*p)/4


def rate(p,d):
    r=I('0.5')-a(p)
    return r*(1-h((d-p)/r))


def slope(p,d):
    q=(d-p)/(I('0.5')-a(p))
    return hp(q)-hp(2*p)*(1+lg(1-q))/2


def run():
    half=I('0.5')
    d=I('0.11002786443835954','0.11002786443835956')
    signs_d=(h(I(d.l))-half,h(I(d.r))-half)
    assert signs_d[0].r<0<signs_d[1].l
    p=I('0.00922876785190','0.00922876785192')
    signs_p=(slope(I(p.l),d),slope(I(p.r),d))
    assert signs_p[0].r<0<signs_p[1].l
    E0=rate(I(0),d)
    E4=rate(p,d)
    mu=a(p)/2
    theta=-lg(1-2*d)
    poly=-I('1.5')-hp(2*d)/(2*hp(d))+2*theta
    assert I('0.01658627').r<mu.l<=mu.r<I('0.01658628').l
    assert I('0.11546786449').r<E4.l<=E4.r<I('0.11546786450').l
    assert (E0-E4).l>Q('0.0043975')
    return dict(log_series_terms=N_TERMS,decimal_places=29,printed_places=21,
                delta=d.bounds(),delta_residuals=[x.bounds() for x in signs_d],
                p0=p.bounds(),p0_derivative=[x.bounds() for x in signs_p],
                E0=E0.bounds(),E4=E4.bounds(),gap=(E0-E4).bounds(),theta=theta.bounds(),
                memory=mu.bounds(),polynomial_power=poly.bounds(),
                gain_doubling=(2*(1-2*d)).bounds(),min_key_coefficient=(1/(1-h(2*d))).bounds())


if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))

