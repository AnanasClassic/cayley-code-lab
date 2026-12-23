"""Числа к доказательствам. Python 3.10+, стандартная библиотека."""
from math import log2, comb
from itertools import combinations, product
from collections import defaultdict


def h(x):
    if x in (0, 1):
        return 0.
    return -x * log2(x) - (1-x)*log2(1-x)


def root(f, a, b):
    for _ in range(72):
        m = (a+b)/2
        if f(m) < 0:
            a = m
        else:
            b = m
    return (a+b)/2


d = root(lambda z: h(z)-.5, 0., .5)
E0 = .5*(1-h(2*d))


def saddle(t):
    def z(a):
        return root(lambda z: (1+a)*(1+z)**(t-1)*(z-1) - (1-a), 1., 3.)
    def weight(a):
        u=(1+z(a))**t-1
        return a*u/(2+(1+a)*u)
    a=root(lambda a: weight(a)-d, 0., 1.)
    y=z(a)
    Q=1+(1+a)/2*((1+y)**t-1)
    e=1+.5*log2(y)+(d*log2(a)-log2(Q))/t
    assert abs(weight(a)-d)<1e-12
    assert abs(y*(1+a)/2*(1+y)**(t-1)/Q-.5)<1e-12
    return a, y, e


def features(t):
    a, z, e = saddle(t)
    u=z/(2+z)
    even,odd=[sum(comb(t,i)*u**i for i in range(j,t+1,2)) for j in range(2)]
    w=sum((d if j else 1-d)*sum(i*comb(t,i)*u**i for i in range(j,t+1,2))/(t*den)
          for j,den in enumerate((even,odd)))
    J=(1-d)*log2(even)+d*log2(odd)-t*w*log2(u)
    g=h(w)-.5
    c=.5*(1-h(2*w))
    b=(J-(t-1)/2)/t
    assert abs(e-(c+g-b))<1e-12 and abs(w+(1-w)*u-.5)<1e-12
    return u,w,J,g,c,b,g-b


def basis(rows):
    # Сокращённая ступенчатая форма подпространства над F_2.
    p={}
    for x in rows:
        for j in sorted(p, reverse=True):
            if (x >> j)&1:
                x ^= p[j]
        if x:
            j=x.bit_length()-1
            for i in p:
                if (p[i] >> j)&1:
                    p[i] ^= x
            p[j]=x
    return tuple(p[j] for j in sorted(p))


def proj_entropy(B,u):
    ans=0.
    for parity,mass in ((0,1-d),(1,d)):
        dist=defaultdict(float)
        for y in range(16):
            if y.bit_count()%2 != parity:
                continue
            key=tuple((y&b).bit_count()%2 for b in B)
            dist[key]+=u**y.bit_count()
        tot=sum(dist.values())
        ans-=mass*sum((v/tot)*log2(v/tot) for v in dist.values())
    return ans


def check():
    print(f'delta={d:.12f}, E0={E0:.12f}')
    for q in (.55,.60,.617894):
        I=.5-.5*(h(2*d*q)+h(2*d*(1-q)))
        print(f'q={q:.6f} I(q)={I:.10f}')
    for w in (.18,.20,.215,.23,.25):
        print(f'w={w:.3f} g={h(w)-.5:.10f} c={.5*(1-h(2*w)):.10f} eta={-(.5-w)*log2(1-.25/(1-w)):.10f}')
    print('t  a  z  threshold_lower')
    for t in range(1,5):
        a,z,e=saddle(t)
        print(t,f'{a:.12f} {z:.12f} {e:.12f}')
        if t in (2,3):
            assert e>E0
    u,w,J,g,c,b,m=features(4)
    print('u, w, J, g, c, b*, list exponent')
    print(*(f'{x:.12f}' for x in (u,w,J,g,c,b,m)))
    assert J-2*h(w)>.5 and J-h(w)>1+b
    assert J/3>.5+b and 2*J/3>1+2*b and b>0
    # Проверка всех ненулевых подпространств проекций в факторе по x.
    V=[1,2,4,7]
    seen=set()
    for l in (1,2,3):
        for rows in combinations(range(1,8),l):
            B=basis(rows)
            if B in seen:
                continue
            seen.add(B)
            shared=sum(basis((*B,v))==B for v in V)
            margin=proj_entropy(B,u)-.5*len(B)-shared*b
            print(f'B={B} dim={len(B)} shared_max={shared} entropy_margin={margin:.10f}')
            if len(B)<3:
                assert margin > .01
            else:
                assert abs(margin)<1e-10
    assert len(seen)==15
    print('15 projections OK')


if __name__ == '__main__':
    check()
