"""Малые конечные проверки. Python 3.10+ с включённым assert."""
from collections import Counter
from itertools import product,combinations
from functools import reduce
from operator import xor
from fractions import Fraction as F
from math import comb
from random import Random
from search import positions,systematic,attempt,records,collision,counts,FREE,SHARED,RADIUS


def masks(n,r):
    return [sum(1<<i for i in T) for T in combinations(range(n),r)]


def representations():
    cases=0
    for n in range(2,9):
        for h in range(1,n//2+1):
            for ell in range(n-2*h+1):
                S=masks(n,h+ell)
                c=Counter(a^b for a,b in product(S,repeat=2) if (a&b).bit_count()==ell)
                expect=comb(2*h,h)*comb(n-2*h,ell)
                assert len(c)==comb(n,2*h) and set(c.values())=={expect}
                cases+=1
    # Две группы по 6 и по одной общей координате в каждой паре.
    S=masks(6,2)
    C=Counter()
    for (a,b),(c,d) in combinations(product(S,repeat=2),2):
        if (a&c).bit_count()==(b&d).bit_count()==1:
            C[(a^c,b^d)]+=1
    assert set(C.values())=={32} and len(C)==225
    print('representation counts:',cases,'one-group shapes and',len(C),'two-group targets, 32 pairs per target')
    lengths=[comb(1024,m)**2 for m in (1,2)]
    padded=[1<<(2*(((n-1).bit_length()+1)//2)) for n in lengths]
    reps=[2*comb(1022,l)**2 for l in (0,1)]
    assert padded==[2**20,2**38] and reps==[2,2088968]
    print('n=4096 raw, padded, representations:',lengths,padded,reps,
          'factor',F(512**3,1022**2))


def tensor():
    # k=3. Повторы одного свободного слова, зависящие от номера ключи.
    # E_A W(z) можно посчитать прямо и по независимым образам двух масок.
    n=3
    q=1<<n
    words=[0,0,1,1,1,2,2,3,4,4,5,6,6,6,6,7]
    def key(i,y):
        return ((y^(y>>1)^(i%3))&(1 if i%2 else 3))
    def wt(t,u,y,v):
        return 4**(2*n-(t^u).bit_count()-(y^v).bit_count())
    elems=Counter((t,y,key(i,y)) for i,t in enumerate(words) if t for y in range(q))
    V=sum(x*x for x in elems.values())
    N=Counter()
    for (t,y,c),a in elems.items():
        N[c]+=a
    U=sum(x*x for x in N.values())
    D=0
    direct=[0,0]
    for A in product(range(q),repeat=n):
        vals=[reduce(xor,(A[j] for j in positions(t)),0) for t in words]
        keys=[key(i,y) for i,y in enumerate(vals)]
        D+=sum(x*x for x in Counter(keys).values())
        for i,j in combinations(range(len(words)),2):
            a,b=words[i],words[j]
            if not a or not b or a==b or keys[i]!=keys[j]:continue
            w=2*wt(a,b,vals[i],vals[j])
            direct[0]+=w
            if not a&b:direct[1]+=w
    mean=F(D,q**n)
    assert F(U,q*q)<=mean and F(V,q)<=mean
    print('conditional counts over',q**n,'matrices: D =',mean,'U =',F(U,q*q),'V =',F(V,q))
    for disjoint in (False,True):
        exact=full=0
        for (a,y,c),m in elems.items():
            for (b,v,k),l in elems.items():
                if k!=c or (disjoint and (a&b)):continue
                term=wt(a,b,y,v)*m*l
                full+=term
                if a!=b:exact+=term
        assert F(direct[disjoint],q**n)==F(exact,q*q)
        assert exact<=full
        print('disjoint =',disjoint,'weighted sum',F(exact,q*q*4**(2*n)),'relaxation',F(full,q*q*4**(2*n)))


def walk():
    # Один слой, M=4. Учитываем массу остановки 1/2, перехода к адресу 1/8.
    trials=0
    floor=ceiling=None
    for keys in product(range(4),repeat=4):
        if keys[0] or any(k>1+max(keys[:i]) for i,k in enumerate(keys) if i):continue
        seen=Counter()
        den=4*(8**(max(keys)+1))
        mass=0
        for h in product([None,0,1,2,3],repeat=max(keys)+1):
            mult=4**h.count(None)
            for start in range(4):
                path=[]
                i=start
                while i!=None and i not in path:
                    path.append(i)
                    i=h[keys[i]]
                pair=[(i,j) for i,j in combinations(sorted(path),2) if keys[i]==keys[j]]
                assert len(pair)<=1
                assert collision(start,keys.__getitem__,h.__getitem__)==(pair[0] if pair else None)
                for ij in combinations(sorted(path),2):seen[ij]+=mult
                mass+=mult
                trials+=1
        assert mass==den and len(seen)==6
        lo,hi=F(min(seen.values()),den),F(max(seen.values()),den)
        floor=lo if floor is None else min(lo,floor)
        ceiling=hi if ceiling is None else max(hi,ceiling)
    print('Floyd and explicit orbit:',trials,'cases, probability of visiting a fixed pair between',floor,'and',ceiling)


def joined_walk():
    # Сцепление двух стартов с одним дополнительным слоем, с. 19.
    def segment(start,keys,h):
        path=[]
        visited=set()
        while start is not None:
            if keys[start] in visited:return None
            path.append(start)
            visited.add(keys[start])
            start=h[keys[start]]
        return path,visited
    checks=0
    for keys in ((0,1,2,3),(0,1,2,2),(0,1,0,1)):
        mass=0
        for h in product([None,0,1,2,3],repeat=max(keys)+1):
            legs=[segment(i,keys,h) for i in range(4)]
            for i,j in product(range(4),repeat=2):
                if not legs[i] or not legs[j] or legs[i][1]&legs[j][1]:continue
                A,B=legs[i][0],legs[j][0]
                y=keys[A[-1]]
                assert h[y] is None
                g=list(h)
                g[y]=j
                assert segment(i,keys,g)[0]==A+B
                mass+=4**h.count(None)*len(A)*len(B)
                checks+=1
        assert F(mass,16*(8**(max(keys)+1)))<=4
    print('two starts joined at one additional layer:',checks,'good paths')


H=tuple(1<<i for i in range(12))+(7,25,97,385,1537,3073,11,21,161,321,1281,2561)


class FixedSplit(Random):
    def shuffle(self,x):
        # Фиксируем множества B,I_1,I_2. Порядок в B остаётся случайным.
        if len(x)==24:
            assert x==list(range(24))
            x[:12]=self.sample(range(12),12)
        else:super().shuffle(x)


def live():
    c=systematic(H,list(range(12)))
    C={c(i<<12) for i in range(1,4096)}
    d=min(x.bit_count() for x in C)
    assert d==4
    print('[24,12,4], exact minimum',d,'multiplicity',sum(x.bit_count()==d for x in C))
    seed=17122026
    T=128
    for rt in (FixedSplit,Random):
        rng=rt(seed)
        found=optimal=0
        rec=[]
        best=25
        for i in range(1,T+1):
            out=attempt(H,rng,(1,1))
            if not out:continue
            found+=1
            x,words,certs=out
            assert x in C and reduce(xor,words)==x
            assert len({reduce(xor,s,0) for b in range(5) for s in combinations(words,b)})==16
            for y,(B,j) in zip(words,certs):
                assert y.bit_count()==6 and y in C and j not in B
                assert systematic(H,B)(1<<j)==y
            if rt==FixedSplit:
                a,b,c1,d1=(y>>12 for y in words)
                assert (a&c1).bit_count()==(b&d1).bit_count()==1
                assert ((a|c1)&(b|d1))==0
            if x.bit_count()==d:optimal+=1
            if x.bit_count()<best:
                best=x.bit_count()
                rec.append((i,best,out))
        print(rt.__name__,'seed',seed,'trials',T,'quartets',found,'optimal',optimal,'records',[(i,w) for i,w,o in rec])
        if rt==FixedSplit:
            # Такой же запуск через интерфейс обновления рекордов.
            assert list(records(H,rt(seed),T,(1,1)))==rec
            assert optimal and rec[-1][1]==4
            print('first minimum and witnesses:',rec[-1][2][:2])
    assert counts(4096)==(1,0)
    assert (FREE,SHARED,RADIUS)==tuple(map(F,('.0000090167725763941361930991',
        '.00000000051058805986673001359839','.49245788710656846899055')))
    print('asymptotic rounded shape at 4096 and 2e9 (no searches):',counts(4096),counts(2_000_000_000))


if __name__=='__main__':
    assert __debug__
    representations()
    tensor()
    walk()
    joined_walk()
    live()
