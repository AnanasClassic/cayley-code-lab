"""Проверки конечных тождеств, стандартный Python 3.10+."""
from random import Random
from itertools import combinations, product, permutations
from collections import Counter
from math import comb, sqrt, isclose
from fractions import Fraction as Q
from functools import reduce
from operator import xor
from implicit import subset,collision,attempt,systematic,positions,block_key


def check_walk():
    # Все разбиения четырёх позиций на равные ключи и все переходы,
    # включая остановку. Сравниваем Флойда с явным обходом.
    checks=0
    for keys in product(range(4),repeat=4):
        if keys[0] or any(k>max(keys[:i])+1 for i,k in enumerate(keys) if i):
            continue
        for arcs in product([None,0,1,2,3],repeat=max(keys)+1):
            for s in range(4):
                path=[]
                x=s
                while x is not None and x not in path:
                    path.append(x)
                    x=arcs[keys[x]]
                matches=[(i,j) for i,j in combinations(sorted(path),2) if keys[i]==keys[j]]
                assert len(matches)<=1
                got=collision(s,keys.__getitem__,arcs.__getitem__)
                assert got==(matches[0] if matches else None)
                checks+=1
    print('Floyd vs explicit orbit:',checks,'cases OK')


def check_blocks():
    # Точное равенство вероятности совпадения доле пересечения в объединении.
    balls=[{y for y in range(8) if (x^y).bit_count()<=1} for x in range(8)]
    hit=[0]*4
    for order in permutations(range(8)):
        indices=[next(y for y in order if y in balls[v]) for v in [0,1,3,7]]
        for j in range(4):
            hit[j]+=indices[0]==indices[j]
    for j in range(4):
        A,B=balls[0],balls[(1<<j)-1]
        assert Q(hit[j],40320)==Q(len(A&B),len(A|B))
    print('ball intersections: 40320 orders x 4 distances, counts',hit)
    cnt=0
    for v in range(3,9):
        for r in range(v+1):
            for i,s in enumerate(combinations(range(v),r)):
                assert subset(range(v),r,i)==sum(1<<t for t in s)
                cnt+=1
    print('subset indexing:',cnt,'OK')


def check_conditional():
    # A имеет размер 3 x 6. Фиксируем образы двух заданных индексов
    # At=0 и At'=1. Они уже попадают в одну ячейку. Полный перебор
    # 8^4 допустимых матриц проверяет распределения всех остальных пар.
    t,t1=9,18
    U={0,t,t1,t^t1}
    words=[(1<<i)^(1<<j) for i in range(3) for j in range(3,6)]
    K=[block_key([(range(3),1,range(8))],v) for v in range(8)]
    assert K[0]==K[1]
    ok={(x,y):Counter() for x,y in combinations(words,2)
        if x not in U and y not in U and x^y not in U}
    total=0
    for a,b,c,d in product(range(8),repeat=4):
        cols=(a,b,c,a,b^1,d)
        A={v:reduce(xor,(cols[i] for i in positions(v)),0) for v in words}
        assert A[t]==0 and A[t1]==1
        total+=sum(cnt**2 for cnt in Counter(K[A[v]] for v in words).values())
        for pair,hist in ok.items():
            hist[A[pair[0]],A[pair[1]]]+=1
    assert ok and all(len(hist)==64 and set(hist.values())=={64} for hist in ok.values())
    far=Q(sum(c*c for c in Counter(K).values()),64)
    assert far<=Q(4,8)
    bound=len(words)**2-2*len(ok)*(1-far)
    assert Q(total,4096)<=bound
    print('conditional pairs:',len(ok),'independent pairs, 4096 matrices, mean F2',Q(total,4096),'<=',bound)


def check_communication():
    # Два бита на участника. Полный перебор входов интерактивного протокола.
    # Открывается только один из двух битов каждого участника в зависимости от истории.
    data=list(product((0,1),repeat=8))
    def protocol(y):
        a=y[0]
        b=y[2+a]
        c=y[4+(a^b)]
        d=y[6+(b^c)]
        return (a,b,c,d)
    def law(rows):
        z=Counter(map(protocol,rows))
        return {q:c/len(rows) for q,c in z.items()}
    def hel2(a,b):
        return sum((sqrt(a.get(t,0))-sqrt(b.get(t,0)))**2 for t in a.keys()|b.keys())
    P=law(data)
    checks=0
    for ix in product((0,1),repeat=4):
        ids=[2*i+j for i,j in enumerate(ix)]
        for labels in product((0,1),repeat=4):
            def cond(L):
                return law([y for y in data if all(y[ids[i]]==labels[i] for i in L)])
            full=cond(range(4))
            singles=[cond([i]) for i in range(4)]
            for q,p in P.items():
                v=p
                for R in singles:
                    v*=R.get(q,0)/p
                assert isclose(full.get(q,0),v)
            for k in range(1,4):
                assert abs(hel2(P,full)-hel2(cond(range(k)),cond(range(k,4))))<1e-10
            assert hel2(P,full)<=4*sum(hel2(P,R) for R in singles)+1e-12
            checks+=1
    print('protocol: 256 inputs,',checks,'sets of constraints, rectangle and distance OK')


def check_moment():
    # Фиксируем s=3 в F_2^5. Вторая степень взвешенного числа
    # троек через полный перебор матриц и независимо через ранги.
    n=5;r=2;s=3
    def span(*rows):
        u={0}
        for y in rows:
            u|={v^y for v in u}
        return u
    def weight(y):
        j=y.bit_count()
        return Q(comb(r,j-1),comb(n,j)) if j else Q(0)
    triples=[]
    for a,b in combinations(range(1,1<<n),2):
        c=s^a^b
        if c<=b or len(span(a,b,c))<8:
            continue
        mass=weight(a)*weight(b)*weight(c)*6
        if mass:
            triples.append((span(a,b,c),mass))
    degree=Counter()
    rhs=Q(0)
    for U,p in triples:
        for V,q in triples:
            dim=3-(len(U&V).bit_length()-1)
            degree[dim]+=1
            rhs+=p*q*Q(1,2**(r*(2+dim)))
    assert set(degree)=={0,1,2}
    rows=[a for a in range(1<<n) if (a&s).bit_count()%2==0]
    lhs=Q(0)
    for A,B in product(rows,repeat=r):
        def ok(U):
            return all((A&v).bit_count()%2==0 and (B&v).bit_count()%2==0 for v in U)
        lhs+=sum(p for U,p in triples if ok(U))**2
    assert lhs/len(rows)**2==rhs
    print('triple moment:',len(rows)**2,'matrices, rank increments',sorted(degree.items()),'moment',rhs)


def check_examples():
    def words(H):
        k=len(H)//2
        complete=systematic(H,tuple(range(k)))
        return {complete(i<<k) for i in range(1,1<<k)}
    def test(H,code,rng,N):
        d=min(x.bit_count() for x in code)
        found=0
        success=[]
        for t in range(1,N+1):
            result=attempt(H,rng,m=1,strict=True)
            if not result:continue
            found+=1
            x,ys,witness=result
            assert x==reduce(xor,ys) and x in code
            for y,(B,p) in zip(ys,witness):
                assert y in code and y.bit_count()==len(H)//4 and p not in B
                assert systematic(H,B)(1<<p)==y
            assert len({reduce(xor,S,0) for m in range(5) for S in combinations(ys,m)})==16
            if x.bit_count()==d:success.append((t,x,ys))
        print('trials',N,'min',d,'returned',found,'optimal',len(success),'first',success[:1])
        return success
    H=tuple(1<<i for i in range(8))+(7,25,42,52,67,133,193,224)
    print('constructed [16,8,4] example, seed=17122026')
    success=test(H,words(H),Random(17122026),1024)
    assert success and success[0][1]==4420
    print('four further systematic codes, d=4, seed=171222')
    rng=Random(171222)
    for _ in range(4):
        while True:
            H=tuple(1<<i for i in range(8))+tuple(rng.getrandbits(8) for _ in range(8))
            code=words(H)
            if min(x.bit_count() for x in code)==4:break
        test(H,code,rng,512)
    H=tuple((8+i)<<e for e in (0,4) for i in range(8))
    C={v for v in range(1,65536) if reduce(xor,(H[i] for i in positions(v)),0)==0}
    assert len(C)==255 and all(sum(((z>>i)&1)<<j for j,z in enumerate(H)) in C for i in range(8))
    print('self-dual direct sum [16,8,4], seed=20261217')
    assert not test(H,C,Random(20261217),512)
    # Здесь промежуточные слова строго тяжелее минимума. У четырёх
    # столбцов A есть предписанная зависимость. Все столбцы H нечётны.
    A=(2220,2724,1634,79,1425,2183,1336,1840,866,1189,1413,2722)
    H=tuple(1<<i for i in range(12))+A
    assert len(set(H))==24 and {y.bit_count() for y in A}=={5}
    assert A[0]^A[1]^A[6]^A[7]==0
    C=words(H)
    assert min(v.bit_count() for v in C)==4
    assert sum(v.bit_count()==4 for v in C)==7
    class FixedSplit(Random):
        def shuffle(self,x):
            # Единственная перестановка длины 24 выбирает B,I_1,I_2.
            # В диагностике фиксируем эти три множества, оставляя
            # порядок координат B и все остальные монеты случайными.
            if len(x)==24:
                assert x==list(range(24))
                x[:12]=self.sample(range(12),12)
            else:
                super().shuffle(x)
    print('constructed [24,12,4], four weight-6 terms, fixed split, seed=17122026')
    successes=test(H,C,FixedSplit(17122026),128)
    assert successes and successes[0][1]==798720
    print('same [24,12,4], uniform permutation, seed=17122026')
    test(H,C,Random(17122026),256)


if __name__=='__main__':
    check_walk()
    check_blocks()
    check_conditional()
    check_communication()
    check_moment()
    check_examples()
