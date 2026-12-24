"""Independent verification of erased sets, lift dimensions and local minima."""
from functools import lru_cache
from check import matrix,META
from companion import restricted
from coveraudit import rank
from collections import Counter
@lru_cache(1024)
def bits(x):
    return [i for i in range(x.bit_length())if x>>i&1]
@lru_cache(None)
def columns(h):
    rows=matrix(h)
    return [sum(((v>>i)&1)<<j for j,v in enumerate(rows))for i in range(META[h]['n'])]
@lru_cache(None)
def r0(h,t):
    g=columns(h)
    return rank(g[i]for i in bits(t))
def unpack(tag):
    return sum(int(w,16)<<(i*64)for i,w in enumerate(tag.split('.')))
@lru_cache(None)
def exact(h,zone,d):
    assert d==0 or d==4
    rows=matrix(h);n=META[h]['n'];B={};lower=[];kernel=restricted(rows,zone)
    assert len(kernel)<=17
    for v in rows:
        while v&zone:
            i=(v&zone).bit_length()-1
            if i in B:v^=B[i]
            else:B[i]=v;break
        else:lower.append(v)
    best=1025;visits=0
    def emit(idx):
        nonlocal best,visits
        x=sum(1<<j for j in idx)
        for j in sorted(B):
            if (B[j]&x).bit_count()%2:x|=1<<j
        assert (x&~zone).bit_count()==len(idx) and all(not(q&x).bit_count()%2 for q in rows)
        for i in range(1<<len(kernel)):
            if i:x^=kernel[(i&-i).bit_length()-1]
            if x:visits+=1;best=min(best,x.bit_count())
    emit(())
    if d:
        outer=[j for j in range(n)if not (zone>>j&1)]
        col={j:sum(((v>>j)&1)<<i for i,v in enumerate(lower))for j in outer}
        prior={}
        for j in outer:
            if not col[j]:emit((j,))
            for a,b in prior.get(col[j],[]):emit((a,b,j))
            for i in outer:
                if i>=j:break
                key=col[i]^col[j]
                if not key:emit((i,j))
                for a,b in prior.get(key,[]):
                    if b<i:emit((a,b,i,j))
            for i in outer:
                if i>=j:break
                prior.setdefault(col[i]^col[j],[]).append((i,j))
    return len(kernel),best,visits

