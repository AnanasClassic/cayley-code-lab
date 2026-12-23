"""Rational enclosures for the two affine-fiber exponents in localentropy.tex.
Only Python's standard library. All interval endpoints are rounded outwards to 36 decimal places.
"""
from fractions import Fraction as Q
from math import isqrt
from dataclasses import dataclass
import argparse, csv
from pathlib import Path
N=10**36
def down(t):return Q((N*t)//1,N)
def up(t):return -down(-t)
@dataclass(frozen=True)
class I:
    lo: Q
    hi: Q
    def __init__(self,l,h=None):
        if h is None:h=l
        assert Q(l)<=Q(h)
        object.__setattr__(self,"lo",down(Q(l)))
        object.__setattr__(self,"hi",up(Q(h)))
    def __neg__(self):return I(-self.hi,-self.lo)
    def __add__(self,y):
        y=asI(y);return I(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __sub__(self,y):return self+(-asI(y))
    def __rsub__(self,y):return y+(-self)
    def __mul__(self,y):
        y=asI(y)
        s=[a*b for a in (self.lo,self.hi)for b in (y.lo,y.hi)]
        return I(min(s),max(s))
    __rmul__=__mul__
    def inv(self):
        assert self.lo>0
        return I(1/self.hi,1/self.lo)
    def __truediv__(self,y):return self*asI(y).inv()
    def __rtruediv__(self,y):return y*self.inv()
    def __pow__(self,p):
        assert type(p)==int and p>=0
        a=I(1)
        for _ in range(p):a=a*self
        return a
    def bracket(self,digits=14):
        s=10**digits
        def fmt(i):
            return ('-' if i<0 else '')+str(abs(i)//s)+'.'+str(abs(i)%s).zfill(digits)
        return fmt((s*self.lo)//1),fmt(-((-s*self.hi)//1))
def asI(x):return x if isinstance(x,I)else I(x)
def series(t):
    assert 1<=t<=2
    v=I((t-1)/(t+1))
    u=v;z=I(0)
    for k in range(41):
        z=z+2*u/(2*k+1)
        u=u*v*v
    return z+I(0,(2*u/(1-v*v)/83).hi)
ln2=series(Q(2))
def logpoint(t):
    assert t>0
    e=0
    while t<1:t*=2;e-=1
    while t>2:t/=2;e+=1
    return e+series(t)/ln2
def log(t):
    a=asI(t)
    return I(logpoint(a.lo).lo,logpoint(a.hi).hi)

# V = F_2^4, missing column 1111. Eight states have odd parity.
X=tuple(range(16)); O=frozenset(v for v in X if v.bit_count()%2)
Z=frozenset([0]);V=frozenset(X)
def fibers(forms):
    result={V}
    for c in forms:
        zero=frozenset(x for x in X if not (x&c).bit_count()%2)
        result|={a for f in result for a in (f&zero,f-zero)if a}
    return result
ALL=fibers(range(1,16));COORD=fibers(range(1,15))
assert len(ALL)==307 and O in ALL-COORD
assert all(a in COORD for a in (Z,V))
m=isqrt(2*N*N)
P=I(Q(m,N),Q(m+1,N))-1
h1=-P*log(P)-(1-P)*log(1-P)
nu=tuple(Q(256 if x==0 else 2 if x in O else 1,279)for x in X)
assert sum(nu)==1
weights=[2*sum((x&c).bit_count()%2 for c in range(1,15))for x in X]
assert weights==[0 if x==0 else 14 if x in O else 16 for x in X]
h4=log(279)-Q(256*8+16,279)
r=h4+24*h1
def solution(b,rich):
    if rich:
        a=b**3/8;c=(b**4-1-b**3)/7
        f=Q(7,279)*b**4/(b**4-1-b**3)
        w=Q(16,279)-f/b
    else:
        c=(b**4-1)/23;a=2*c
        f=Q(23,279)*b**4/(b**4-1);w=I(0)
    d=P*b/(b-1)
    return a,c,f,w,d,4*f+3*w+24*d-r
def zroot(rich):
    lo=Q(171,100);hi=Q(172,100)
    def eq(p):return solution(I(p),rich)[-1]
    assert eq(lo).lo>0 and eq(hi).hi<0
    for _ in range(65):
        m=(lo+hi)/2
        y=eq(m)
        if y.lo>0:lo=m
        elif y.hi<0:hi=m
        else:raise ArithmeticError('increase interval precision')
    return I(lo,hi)
def check(rich):
    b=zroot(rich)
    a,c,f,w,d,err=solution(b,rich)
    assert err.lo<=0<=err.hi and (1-a).lo>0 and (a-c).lo>0 and c.lo>0
    assert (1-w-f).lo>0 and w.lo>=0 and f.lo>0 and 0<d.lo<d.hi<1
    z={x:I(1)if x==0 else a if x in O else c for x in X}
    # Tight sums are identities from the formulas. Every other
    # inequality (except the single missing fiber) is strict.
    tight={Z,V,O} if rich else {Z,V}
    slack=[]
    for A in ALL:
        t=len(A).bit_length()-1
        assert 1<<t==len(A)
        s=b**t-sum(z[x]for x in A)
        if A in tight:assert s.lo<=0<=s.hi
        elif A==O:assert s.hi<0
        else:assert s.lo>0;slack.append(s.lo)
    # Check compatibility of the displayed formulas with both
    # primal and dual values. Marginal identities hold symbolically.
    def zero(a):assert a.lo<=0<=a.hi and a.hi-a.lo<Q(1,10**18)
    for x in X:zero(f*z[x]/b**4+(w/8 if x in O else 0)+(1-f-w if x==0 else 0)-nu[x])
    zero(d*(b-1)/b-P)
    E=(r*(1-log(b))+(16*log(a)+7*log(c))/279+24*P*log(b-1))/52
    def ent(qs):return -sum(q*log(q)for q in qs)
    direct=(r-f*ent([z[x]/b**4 for x in X])-w*3-24*d*ent([1/b,(b-1)/b]))/52
    zero(E-direct)
    return dict(b=b,a=a,c=c,f=f,w=w,d=d,min_other_slack_lb=I(min(slack)),exponent=E)
def values():
    result=dict(r=r,rate=(28-r)/52,weight=(Q(336,279)+24*P)/52)
    assert (result["weight"]*52).hi<14
    for rich,key in [(False,"physical"),(True,"linear")]:
        result.update({key+"_"+k:v for k,v in check(rich).items()})
    result["gap"]=result["physical_exponent"]-result["linear_exponent"]
    assert result["gap"].lo>Q(68,10**7) and result["gap"].hi<Q(69,10**7)
    return result
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--csv",type=Path)
    opt=parser.parse_args()
    print(len(COORD),"coordinate fibers,",len(ALL),"all fibers")
    rows=[(k,*v.bracket())for k,v in values().items()]
    for row in rows:print(*row)
    if opt.csv:
        with opt.csv.open("w",newline="")as fp:
            g=csv.writer(fp,lineterminator="\n")
            g.writerow(["quantity","lower","upper"]);g.writerows(rows)
