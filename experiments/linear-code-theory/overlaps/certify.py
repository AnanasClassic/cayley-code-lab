"""Строгая проверка двух глобальных оценок. Стандартный Python 3.10+, без -O.
Только целые числа и рациональные интервалы с направленным округлением.
find.py не вызывается. Контрактность проверяется по интервальному якобиану.
"""
from fractions import Fraction as F

PREC = 90
SCALE = 10**PREC


def up(a, b):
    assert b > 0
    return -((-a)//b)


def point(x):
    x = F(x)
    a,b = x.numerator*SCALE, x.denominator
    return Box(a//b,up(a,b))


def asbox(a):
    return a if isinstance(a,Box) else point(a)


class Box:
    """Оба конца выражены в единицах 10^(-PREC)."""
    def __init__(self,lo,hi):
        assert type(lo)==type(hi)==int and lo<=hi
        self.lo,self.hi=lo,hi
    def __neg__(self):
        return Box(-self.hi,-self.lo)
    def __add__(self,b):
        if isinstance(b,Jet):return NotImplemented
        b=asbox(b)
        return Box(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return b+(-self)
    def __mul__(self,b):
        if isinstance(b,Jet):return NotImplemented
        b=asbox(b)
        vals=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return Box(min(vals)//SCALE,up(max(vals),SCALE))
    __rmul__=__mul__
    def recip(self):
        if self.hi<0:return -(-self).recip()
        assert self.lo>0
        return Box(SCALE**2//self.hi,up(SCALE**2,self.lo))
    def __truediv__(self,b):
        if isinstance(b,Jet):return NotImplemented
        return self*asbox(b).recip()
    def __rtruediv__(self,b):
        return b*self.recip()
    def __lt__(self,b):
        return self.hi<asbox(b).lo
    def __gt__(self,b):
        return self.lo>asbox(b).hi
    def maxabs(self):
        return max(abs(self.lo),abs(self.hi))
    def mid(self):
        return F(self.lo+self.hi,2*SCALE)
    def show(self,places=23):
        unit=10**(PREC-places)
        def dec(v):
            a,b=divmod(abs(v),10**places)
            return ('-' if v<0 else '')+str(a)+'.'+str(b).zfill(places)
        return '['+dec(self.lo//unit)+', '+dec(up(self.hi,unit))+']'


class Jet:
    """Значение и четыре частные производные на всём параллелепипеде."""
    def __init__(self,val,dx=(0,0,0,0)):
        self.v=asbox(val)
        self.d=tuple(asbox(x) for x in dx)
    def __neg__(self):
        return Jet(-self.v,[-x for x in self.d])
    def __add__(self,b):
        b=jet(b)
        return Jet(self.v+b.v,[x+y for x,y in zip(self.d,b.d)])
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return b+(-self)
    def __mul__(self,b):
        b=jet(b)
        return Jet(self.v*b.v,[x*b.v+self.v*y for x,y in zip(self.d,b.d)])
    __rmul__=__mul__
    def recip(self):
        return Jet(1/self.v,[-x/(self.v*self.v) for x in self.d])
    def __truediv__(self,b):
        return self*jet(b).recip()
    def __rtruediv__(self,b):
        return b*self.recip()


def jet(b):
    return b if isinstance(b,Jet) else Jet(b)


def log_unit(x):
    # ln x, 1<=x<=2. В остатке используем (x-1)/(x+1)<=1/3.
    assert SCALE<=x.lo<=x.hi<=2*SCALE
    v=(x-1)/(x+1)
    v2=v*v
    acc=point(0)
    N=100
    for i in reversed(range(N)):
        acc=point(F(1,2*i+1))+acc*v2
    tail=F(2,(2*N+1)*3**(2*N+1))*F(9,8)
    return 2*v*acc+Box(0,point(tail).hi)


LN2=log_unit(point(2))


def log_end(a):
    assert a>0
    e=a.bit_length()-SCALE.bit_length()
    if (a<<max(-e,0))<(SCALE<<max(e,0)):e-=1
    mant=point(F(a<<max(-e,0),SCALE<<max(e,0)))
    return e+log_unit(mant)/LN2


def lg(x):
    if isinstance(x,Jet):
        return Jet(lg(x.v),[v/(x.v*LN2) for v in x.d])
    x=asbox(x)
    return Box(log_end(x.lo).lo,log_end(x.hi).hi)


def h(x):
    return -x*lg(x)-(1-x)*lg(1-x)


def bit(z,r):
    norm=1+2*z*r+r*r
    marginal=r*(z+r)/norm
    distance=2*z*r/norm
    inv=lg(r)/lg(marginal/(1-marginal))
    return marginal,distance,inv,lg(norm)+2*inv*lg(1-marginal)


def terms(vec,disjoint):
    z,s,t,delta=vec
    if disjoint:
        u=s
        d=2*s
        b=lg(u/(z*(1-2*u)))/lg(u/(1-u))
        C=2*b*lg(1-u)-lg(1-2*u)
    else:
        u,d,b,C=bit(z,s)
    v,q,l,K=bit(z,t)
    return u,d,b,C,v,q,l,K


def residual(vec,disjoint):
    z,s,t,delta=vec
    u,d,b,C,v,q,l,K=terms(vec,disjoint)
    return [h(u)+h(v)-1,d+q-2*delta,b-l-point('0.25'),h(delta)-point('0.5')]


def inverse(rows):
    # Обращение рациональной матрицы. Для доказательства нам нужна
    # невырожденная постоянная матрица, её элементы далее округляем наружу.
    a=[row[:]+[F(i==j) for j in range(4)] for i,row in enumerate(rows)]
    for i in range(4):
        assert a[i][i]!=0
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(4):
            if j!=i:a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [[point(x) for x in row[4:]] for row in a]


# Центры с запасом точности и радиус 10^(-37). Первые три координаты
# у второй системы имеют смысл z, u, t. В первой это z, s, t.
CENTRES=[
    ['.28216601647162442570538196017711689710545717027415326',
     '.00003195613456809292930289849635839577772156048693019',
     '.98084376078956359175790153194275502700847087019921665'],
    ['.28216599344063611194862240435312769094343771529212980',
     '.00000900843155572541549055375797387284208299908742972',
     '.98085283239465817370904260876303141822243525252584308']]
DELTA='.11002786443835955126181170433498946017711490509189493'


def certify_root(disjoint):
    ctr=list(map(point,CENTRES[int(disjoint)]+[DELTA]))
    radius=10**(PREC-37)
    box=[v+Box(-radius,radius) for v in ctr]
    args=[Jet(x,[int(i==j) for j in range(4)]) for i,x in enumerate(box)]
    jac=[row.d for row in residual(args,disjoint)]
    A=inverse([[x.mid() for x in row] for row in jac])
    res=residual(ctr,disjoint)
    # G(x)=x-A*F(x). Проверяем ||DG||_inf и ||G(x0)-x0||_inf.
    norm=0
    for i,row in enumerate(A):
        bound=0
        for j in range(4):
            m=int(i==j)-sum(row[k]*jac[k][j] for k in range(4))
            bound+=m.maxabs()
        norm=max(norm,bound)
    shift=max(sum(w*r for w,r in zip(row,res)).maxabs() for row in A)
    assert norm*2<SCALE and shift*2<radius
    print('radius 1e-37, derivative <=',Box(0,norm).show(30),
          'shift/radius <=',Box(0,up(shift*SCALE,radius)).show(20))
    return box


def upper(delta,p,j,y):
    d,q=2*p,2*(delta-p)
    u=p+2*j
    a=h(u)/2
    f=(1-h(y))/2
    assert 0<p<delta and 0<u<point('.001') and u/4<point('.01')
    assert 0<q/2<y<point('.5') and q<2*y*(1-y)
    assert j.lo>=0 and 2*j<1-d
    G=(1-h(d)-h(q))/2
    g=p if j.hi==0 else p+(1-d)*h(2*j/(1-d))/2
    b=(h(y)-q-(1-q)*h((y-q/2)/(1-q)))/2
    return a,f,G,g,b,G+3*a/2+b-g


def certify(disjoint):
    print('disjoint' if disjoint else 'overlap allowed')
    root=certify_root(disjoint)
    z,s,t,delta=root
    u,d,b,C,v,q,l,K=terms(root,disjoint)
    assert 0<delta<point('.5') and 0<t<1 and 0<s<1
    assert 0<z<point('.29') and point('.5')<l<point('.75') and l<b<1
    # Доказательство сжатия для свободного бита в случае без пересечений.
    assert 8<b/(1-b)<9 and F(9)*F('.29')**9<1
    p=d/2
    j=point(0) if disjoint else (u-p)/2
    if not disjoint:assert j>0
    E=1-l-(C+K)/2+delta*lg(z)
    a,f,G,g,loss,Eup=upper(delta,p,j,v)
    assert (E-Eup).maxabs()<10**(PREC-28)
    assert (a-f).maxabs()<10**(PREC-28)
    basis=(1-h(2*delta))/2
    cap=1-point('.625')-(lg(point('1.25'))-point('.25'))-2*delta
    assert cap>point('.08') and E-cap<point('.04')
    assert E<point('.12') and basis>E
    for name,x in [('z',z),('s',s),('t',t),('delta',delta),('d',d),('q',q),
                   ('u',u),('y',v),('1/P',b),('1/Q',l),('log2 CF',C),('log2 CB',K),
                   ('p',p),('j',j),('a',a),('G',G),('g',g),('loss',loss),
                   ('cap exponent',cap),('dual E',E),('primal E',Eup),('E0',basis)]:
        print(name,x.show())
    if not disjoint:
        old=upper(delta,point('.000009'),point(0),point('.492464'))[-1]
        print('previous rational upper',old.show())
        rat=list(map(point,['.0000090167725763941361930991',
                            '.00000000051058805986673001359839',
                            '.49245788710656846899055']))
        a,f,G,g,loss,Er=upper(delta,*rat)
        assert f>a and Er.hi-E.lo<10**(PREC-22)
        print('rational f-a',(f-a).show(30))
        print('rational upper',Er.show())
        assert point('.11986395831451000')<E<point('.11986395831451001')
        print('n per one shared bit',(1/j).show(3))
        assert (Er-basis)<0
    else:
        assert point('.11986395905045140')<E<point('.11986395905045141')
    return E


if __name__=='__main__':
    assert __debug__
    E=certify(False)
    D=certify(True)
    gap=D-E
    print('disjoint minus overlap',gap.show())
    print('n per factor 2 in exponents only',(1/gap).show(3))
    assert point('.00000000073594')<gap<point('.00000000073595')
    print('All interval checks passed.')
