"""Независимые конечные проверки. Стандартный Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random


def span(rows):
    U={0}
    for y in rows:
        U.update([z^y for z in U])
    return U


def bits(x):
    return x.bit_count()


def scalar(x,y):
    return bits(x & y) % 2


def matrices():
    # Все матрицы 2 на 4 с равномерными элементами, включая вырожденные.
    n,r=4,2
    base=[sum(1<<i for i in B) for B in combinations(range(n),r)]
    y=3
    bs=[b for b in base if bits(y & ~b)==1]
    flag=[]
    for H in product(range(1<<n),repeat=r):
        C=[x for x in range(1<<n) if not any(scalar(x,z) for z in H)]
        counts=Counter()
        good={b:len(span([z&b for z in H]))==1<<r for b in base}
        for b in base:
            if good[b]:
                for j in range(n):
                    if not (b>>j)&1:
                        x,=[x for x in C if x&~b==1<<j]
                        counts[x]+=1
        for x in range(1,1<<n):
            w=bits(x)
            cand=[b for b in base if bits(x & ~b)==1]
            a=F(sum(good[b] for b in cand),len(cand)) if cand else F(0)
            rhs=F(comb(r,w-1),comb(n,w))*a if x in C else 0
            assert F(counts[x],len(base)*(n-r))==rhs
        if y in C:
            flag.append([good[b] for b in bs])
    def kap(t):
        v=F(1)
        for i in range(1,t+1):
            v*=1-F(1,2**i)
        return v
    for i,a in enumerate(bs):
        for j,b in enumerate(bs):
            if (a&y)==(b&y):
                assert F(sum(t[i]*t[j] for t in flag),len(flag))==kap(r)*kap(bits(a&~b))
    print("generator: all 256 matrices 2x4, 3840 candidate probabilities, joint rank OK")


def four():
    # Малый тест второй степени. Восемь координат нужны для всех размерностей пересечения.
    n,r,x=8,2,3
    S=[y for y in range(1<<n) if bits(y)==2]
    R=[]
    # Четыре простых пути длины четыре из позиции 0 в 1, во всех порядках рёбер.
    from itertools import permutations
    for middle in ((2,3,4),(3,4,5),(4,5,6),(5,6,7)):
        route=(0,)+middle+(1,)
        edges=tuple((1<<i)^(1<<j) for i,j in zip(route,route[1:]))
        assert len(span(edges))==16 and x in span(edges)
        R.extend(permutations(edges))
    assert len(R)==96
    # Каждая из четырёх корзин сохраняет каждое слово с вероятностью 1/2.
    # Подсчёт 1. Общие строки и размерность пересечения в факторе по x.
    spaces=[span(Ri) for Ri in R]
    hist=Counter()
    for i,ri in enumerate(R):
        for j,rj in enumerate(R):
            s=len(spaces[i]&spaces[j]).bit_length()-2
            d=sum(a==b for a,b in zip(ri,rj))
            hist[s,d]+=1
    assert {s for s,d in hist}==set(range(4))
    predicted=sum(F(v,2**(r*(6-s)+8-d)) for (s,d),v in hist.items())
    # Подсчёт 2. Явно усредняем по всем H с Hx=0, не используя формулу рангов.
    allowed=[y for y in range(1<<n) if not scalar(x,y)]
    first=second=0
    for H in product(allowed,repeat=r):
        C={y for y in S if not any(scalar(y,z) for z in H)}
        valid=[a for a in R if all(v in C for v in a)]
        first+=len(valid)
        # 2^d = число подмножеств совпавших слотов.
        for mask in range(16):
            freq=Counter(tuple(a[i] for i in range(4) if mask>>i&1) for a in valid)
            second+=sum(v*v for v in freq.values())
    assert F(first,2**4*len(allowed)**r)==F(len(R),2**(3*r+4))
    assert F(second,2**8*len(allowed)**r)==predicted
    print("quadruples: matrices conditional on Hx=0 =",len(allowed)**r,"tuples =",len(R))
    print("intersection, shared slots:",sorted(hist.items()))
    print("E[Z] =",F(first,2**4*len(allowed)**r),"E[Z^2] =",predicted,"both counts agree")


def small_sample():
    n,k=24,12
    rng=Random(170012)
    hist=Counter()
    for trial in range(64):
        while True:
            C=span([rng.getrandbits(n) for _ in range(k)])
            if len(C)==1<<k:
                break
        d=min(map(bits,C-{0}))
        X={v for v in C if bits(v)==d}
        for w in (5,6,7):
            S=sorted(v for v in C if bits(v)==w)
            if not S:
                hist[w,'empty']+=1
                continue
            U={0}
            for m in range(1,k+5):
                y=rng.choice(S)
                U.update([v^y for v in U])
                if m in (k-4,k,k+4):
                    hist[w,m,'hit']+=int(bool(X & U))
                    hist[w,m,'full']+=int(len(U)==1<<k)
                    hist[w,m,'rank']+=len(U).bit_length()-1
    for w in (5,6,7):
        print(f'n=24 k=12 trials=64 seed=170012 weight={w} empty={hist[w,"empty"]}')
        for m in (k-4,k,k+4):
            print(' m=%d  rank_sum=%d  full=%d  contains_min=%d'%
                (m,hist[w,m,'rank'],hist[w,m,'full'],hist[w,m,'hit']))


if __name__=='__main__':
    matrices()
    four()
    small_sample()
