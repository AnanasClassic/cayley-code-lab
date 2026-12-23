"""Независимые строгие границы для констант. Все операции рациональные."""
from fractions import Fraction as Q


def floorQ(x):
    digits=10**25
    return Q((x*digits).numerator//(x*digits).denominator,digits)


def lnunit(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    # ln x = 2 atanh z. Оставшийся хвост не больше геометрического.
    m=20
    v=2*sum(z**i/i for i in range(1,2*m,2))
    tail=2*z**(2*m+1)/((2*m+1)*(1-z*z))
    return floorQ(v),-floorQ(-v-tail)


l2,h2=lnunit(Q(2))


def log(x):
    x=Q(x)
    assert x>0
    e=0
    while x<1:
        x*=2
        e-=1
    while x>=2:
        x/=2
        e+=1
    l,h=lnunit(x)
    return floorQ(l/h2)+e,-floorQ(-h/l2)+e


def entropy(x):
    l,u=log(x)
    r,v=log(1-x)
    return -x*u-(1-x)*v, -x*l-(1-x)*r


def check():
    dl,du=Q('.11002786443835'),Q('.11002786443837')
    assert entropy(dl)[1]<Q('.5')<entropy(du)[0]
    elo=(1-entropy(2*du)[1])/2
    ehi=(1-entropy(2*dl)[0])/2
    assert Q('.119865375400')<elo<ehi<Q('.119865375402')
    print('delta and E0 certified')
    for t,a,z,target in [(2,'.181191281','1.301232439','.14309820'),(3,'.150938103','1.158358131','.12773635')]:
        a,z=Q(a),Q(z)
        G=1+(1+a)*((1+z)**t-1)/2
        L=1+log(z)[0]/2+(du*log(a)[0]-log(G)[1])/t
        assert L>Q(target)>ehi
        print('t =',t,'lower bound >',target)
    zl,zu=Q('1.08380244064900'),Q('1.08380244064903')
    def A(z):
        D=(1+z)**3*(z-1)
        return (1-D)/(1+D)
    def G(a,z):
        return 1+(1+a)*((1+z)**4-1)/2
    def delta_of(z):
        a=A(z)
        return a*((1+z)**4-1)/(2*G(a,z))
    # Интервал для z выбран достаточно широким, чтобы заключить весь интервал для delta.
    while not (delta_of(zl)>du and delta_of(zu)<dl):
        zl-=Q('0.0000000000001')
        zu+=Q('0.0000000000001')
    al,au=A(zu),A(zl)
    assert 0<al<au<1
    sl=1+log(zl)[0]/2+(du*log(al)[0]-log(G(au,zu))[1])/4
    su=1+log(zu)[1]/2+(dl*log(au)[1]-log(G(al,zl))[0])/4
    assert Q('.109406938116')<sl<su<Q('.109406938120')<elo
    print('z in',zl,zu,'sigma in (0.109406938116, 0.109406938120)')
    ul,uu=zl/(2+zl),zu/(2+zu)
    wl,wu=(Q('.5')-uu)/(1-uu),(Q('.5')-ul)/(1-ul)
    assert Q('.22904938983')<wl<wu<Q('.22904938985')
    def Z0(u):
        return 1+6*u*u+u**4
    def Z1(u):
        return 4*u+4*u**3
    assert Z1(ul)>1
    jl=(1-du)*log(Z0(ul))[0]+dl*log(Z1(ul))[0]-4*wl*log(uu)[1]
    ju=(1-dl)*log(Z0(uu))[1]+du*log(Z1(uu))[1]-4*wu*log(ul)[0]
    assert Q('2.1779179385')<jl<ju<Q('2.1779179388')
    hl,hu=entropy(wl)[0],entropy(wu)[1]
    cl,cu=(1-entropy(2*wu)[1])/2,(1-entropy(2*wl)[0])/2
    bl,bu=(jl-Q('1.5'))/4,(ju-Q('1.5'))/4
    assert Q('.16947948')<bl<bu<Q('.16947949')
    assert jl-2*hu>Q('.625') and jl-hu>Q('1.401')
    assert jl/3>Q('.725') and 2*jl/3>Q('1.451')
    assert Q('.5')+bu<Q('.67') and 1+2*bu<Q('1.339')
    assert -(Q('.5')-wu)*log(1-Q('.25')/(1-wl))[1]>Q('.14')
    assert hl-Q('.5')+cl-su>3*Q('.05649316')
    assert Q('.10687100')<sl-cu<su-cl<Q('.10687102')
    def rho(u):
        return 4*u*u/Z0(u)
    # rho возрастает вплоть до u=1.
    rl=(1-dl)*rho(ul)+dl/2
    ru=(1-du)*rho(uu)+du/2
    q=lambda r: 1-Q('.25')/(1-r)
    assert Q('.64009852')<q(ru)<q(rl)<Q('.64009854')
    print('omega, J, eta, b*, list size, all entropy gaps, memory bound, pair mask OK')


if __name__=='__main__':
    check()
