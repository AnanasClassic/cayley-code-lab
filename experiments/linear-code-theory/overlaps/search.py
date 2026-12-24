"""Поиск четвёрок с пересечениями. Только локальные малые тесты, Python >= 3.10.
H задаётся столбцами как кортеж n целых с r=n//2 значимыми битами.
rng в доказательстве даёт независимые биты. В проверках фиксировано зерно.
Коды и множества координат представлены битовыми масками.
"""
from math import comb
from fractions import Fraction
from functools import reduce
from operator import xor


def positions(mask):
    while mask:
        low=mask & -mask
        yield low.bit_length()-1
        mask^=low


def add_column(table,value,bit):
    while value:
        j=value.bit_length()-1
        if j not in table:
            table[j]=value,bit
            return True
        row,b=table[j]
        value^=row
        bit^=b
    return False


def systematic(H,B):
    table={}
    for j in B:
        if not add_column(table,H[j],1<<j):
            return None
    def word(U):
        value=reduce(xor,(H[j] for j in positions(U)),0)
        x=U
        while value:
            row,b=table[value.bit_length()-1]
            value^=row
            x^=b
        return x
    return word


def single_free_basis(H,y):
    """Сертификат, что y является словом с одной свободной единицей."""
    pivot=next(positions(y))
    B=[]
    table={}
    for j in positions(y^(1<<pivot)):
        if not add_column(table,H[j],1<<j):
            return None
        B.append(j)
    for j in positions(((1<<len(H))-1)^y):
        if add_column(table,H[j],1<<j):
            B.append(j)
    if len(B)!=len(H)//2:
        return None
    assert systematic(H,B)(1<<pivot)==y
    return tuple(B),pivot


def subset(items,m,index):
    """Лексикографическая разнумерация без хранения всех подмножеств."""
    assert 0<=index<comb(len(items),m)
    x=0
    for j,v in enumerate(items):
        if not m:
            break
        take=comb(len(items)-1-j,m-1)
        if index<take:
            x|=1<<v
            m-=1
        else:
            index-=take
    assert m==0 and index==0
    return x


def pmod(a,f):
    while a and a.bit_length()>=f.bit_length():
        a ^= f << (a.bit_length()-f.bit_length())
    return a


def pgcd(a,b):
    while b:
        a,b=b,pmod(a,b)
    return a


def pmul(a,b,f):
    p=0
    while b:
        if b&1:
            p^=a
        b>>=1
        a<<=1
        if a.bit_length()==f.bit_length():
            a^=f
    return p


def irreducible(d,rng):
    """Ищем неприводимый двоичный многочлен степени d>=2."""
    assert d>=2
    while True:
        f=(1<<d)|rng.getrandbits(d)|1
        x=2
        for _ in range(d//2):
            x=pmul(x,x,f)
            if pgcd(x^2,f)!=1:
                break
        else:
            return f


def lz_hash(logL,keybits,rng):
    """Слои Lyu--Zhu, §4.1. Вершины 0,...,L-1. Остановка кодируется None."""
    assert logL>0 and logL%2==0
    d=max(keybits,logL+1)
    f=irreducible(d,rng)
    tables=[[rng.getrandbits(d) for _ in range(20*logL)]
            for __ in range(logL//2)]
    def h(key):
        assert key<1<<d
        for a in tables:
            x=0
            for c in a:
                x=pmul(x,key,f)^c
            if x&(1<<logL):
                return x&((1<<logL)-1)
        return None
    return h


def collision(start,key,h):
    """Флойд. Проверяет равенство самих ключей в точке слияния."""
    def step(i):
        return None if i is None else h(key(i))
    a=step(start)
    b=step(a)
    while a is not None and b is not None and a!=b:
        a=step(a)
        b=step(step(b))
    if a is None or b is None:
        return None
    a=start
    if a==b:
        return None
    while a!=b:
        old_a,old_b=a,b
        a,b=step(a),step(b)
    if key(old_a)==key(old_b):
        return tuple(sorted((old_a,old_b)))
    return None


FREE=Fraction('.0000090167725763941361930991')
SHARED=Fraction('.00000000051058805986673001359839')
RADIUS=Fraction('.49245788710656846899055')


def counts(n):
    """Уникальные и общие позиции для одного слагаемого в своей группе."""
    return max(1,round(FREE*n/4)),round(SHARED*n/2)


def partition(B,rng):
    # B уже случайно упорядочен. Длины отличаются не более чем на единицу.
    r=len(B)
    t=min(r,(2*r).bit_length()-1)
    m=r//t
    ans=[]
    i=0
    for j in range(m):
        length=r//m+int(j<r%m)
        perm=list(range(1<<length))
        rng.shuffle(perm)
        radius=(RADIUS*length).__floor__()
        ans.append((B[i:i+length],radius,perm))
        i+=length
    return ans


def block_key(blocks,v):
    result=0
    for b,r,perm in blocks:
        x=sum(((v>>i)&1)<<j for j,i in enumerate(b))
        center=next(z for z in perm if (x^z).bit_count()<=r)
        result=(result<<len(b))|center
    return result


def attempt(H,rng,shape=None):
    """Вернуть (слово, четыре слагаемых, сертификаты) или None.
    По умолчанию параметры округлены из точного решения.
    Для малых тестов shape=(h,l) задаёт числа уникальных и общих
    позиций в одном слагаемом. Одно слово задаётся h+l позициями.
    """
    n=len(H)
    assert n%2==0
    k=n//2
    unique,shared=counts(n) if shape is None else shape
    m=unique+shared
    assert unique>=1 and shared>=0 and 2*unique+shared<=k//2
    perm=list(range(n))
    rng.shuffle(perm)
    B,I,J=perm[:k],perm[k:k+k//2],perm[k+k//2:]
    word=systematic(H,B)
    if word is None:
        return None
    blocks=partition(B,rng)
    width=comb(len(J),m)
    size=comb(len(I),m)*width
    logL=2*(((size-1).bit_length()+1)//2)
    def parts(j):
        i,h=divmod(j,width)
        return subset(I,m,i),subset(J,m,h)
    def key(j):
        if j>=size:
            return (1<<k)+j
        a,b=parts(j)
        return block_key(blocks,word(a^b))
    f=lz_hash(logL,max(k,logL)+1,rng)
    pair=collision(rng.getrandbits(logL),key,f)
    if pair is None:
        return None
    a,b=pair
    assert a<size and b<size
    masks=parts(a)+parts(b)
    if any((masks[i]&masks[i+2]).bit_count()!=shared for i in (0,1)):
        return None
    assert reduce(xor,masks).bit_count()==4*unique
    words=tuple(word(x) for x in masks)
    if any(not 24*n<=100*y.bit_count()<=26*n for y in words):
        return None
    cert=tuple(single_free_basis(H,y) for y in words)
    if not all(cert):
        return None
    x=reduce(xor,words)
    assert x and not reduce(xor,(H[j] for j in positions(x)),0)
    return x,words,cert


def records(H,rng,attempts,shape=None):
    """Выдаёт улучшения за attempts попыток вместе с номером шага.
    Не требует знания минимума. Пустой итог означает отсутствие находок.
    Возвращает текущий вес, слово и четыре свидетельства в result.
    """
    assert len(H)>=8 and len(H)%2==0 and attempts>=0
    assert all(0<=a<1<<(len(H)//2) for a in H)
    best=len(H)+1
    for step in range(1,attempts+1):
        result=attempt(H,rng,shape)
        if result and result[0].bit_count()<best:
            best=result[0].bit_count()
            yield step,best,result
