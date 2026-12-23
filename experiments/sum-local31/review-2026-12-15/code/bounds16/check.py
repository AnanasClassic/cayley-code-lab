"""Finite checks for the counting and basis-walk identities. Not a proof of an asymptotic result."""
from itertools import combinations
from functools import lru_cache,reduce
from collections import defaultdict, Counter
from operator import xor
from math import comb,log2,isclose
import random,json
from pathlib import Path
assert __debug__
def h(x):return -x*log2(x)-(1-x)*log2(1-x)
def exponent(rate):
    lo,hi=0.,.5
    for _ in range(90):
        t=(lo+hi)/2
        if h(t)<1-rate:lo=t
        else:hi=t
    return t,(1-rate)*(1-h(t/(1-rate)))
n,r=14,8
k=n-r
rng=random.Random(16122026)
columns=rng.sample([j for j in range(256)if j.bit_count()%2],n)
allpos=frozenset(range(n))
@lru_cache(None)
def rank(b):
    piv={}
    for i in sorted(b):
        y=columns[i]
        while y and y.bit_length() in piv:y^=piv[y.bit_length()]
        if y:piv[y.bit_length()]=y
    return len(piv)
assert rank(allpos)==r
words=[frozenset(s)for t in range(1,n+1) for s in combinations(range(n),t)
           if not reduce(xor,(columns[i]for i in s),0)]
assert len(words)==2**k-1
d=min(map(len,words));assert d==4
circuits=[s for s in words if rank(s)==len(s)-1]
assert all(any(v<=x for v in circuits)for x in words)
# Propagate a random greedy basis exactly over all independent partial subsets.
law={frozenset():1.}
for i in range(r):
    new=defaultdict(float)
    for partial,mass in law.items():
        choices=[partial|{j} for j in allpos-partial if rank(partial|{j})==i+1]
        for x in choices:new[x]+=mass/len(choices)
    law=dict(new)
assert isclose(sum(law.values()),1.)
allsets=[frozenset(f)for f in combinations(range(n),r)]
bases=[b for b in allsets if rank(b)==r]
assert set(law)==set(bases)
# A valid pair induces one exchange between unordered bases, reversible across the edge.
edges={b:[(b-{i})|{j}for i in b for j in allpos-b if (b-{i})|{j} in law]for b in bases}
weight={b:1/sum((1-len(v)/(k*r))**l for l in range(32)) for b,v in edges.items()}
assert all(1/32<=z<=1 for z in weight.values())
def move(dist):
    nxt=defaultdict(float)
    for b,v in edges.items():
        rate=1/(k*r*weight[b])
        nxt[b]+=dist[b]*(1-len(v)*rate)
        for t in v:nxt[t]+=dist[b]*rate
    return dict(nxt)
eq=move(weight)
err=max(abs(eq[b]-weight[b]) for b in bases)
assert err<1e-12
v=law.copy()
for i in range(4):v=move(v)
assert max(v.values())<=32*max(law.values()) and isclose(sum(v.values()),1.)
# Artificial toy window of two bits. A given four free positions are marked.
# Double count (B, four free positions, two parity positions) by bases and by words.
ell=2;cap=6
checkwords=[s for s in circuits if 4<=len(s)<=cap]
patterns=0
for b in bases:
    seen=set()
    for x in checkwords:
        free=x-b
        if len(free)==4:
            assert free not in seen;seen.add(free)
            patterns+=comb(r-len(x&b),ell)
a=patterns/(len(allsets)*comb(k,4)*comb(r,ell))
total=0.
for x in checkwords:
    j=len(x)
    # exact probability of the restricted support over all orderings, before rank test
    plain=sum(comb(r-len(x&b),ell) for b in allsets if len(x-b)==4)
    lhs=plain/(len(allsets)*comb(k,4)*comb(r,ell))
    rhs=comb(r-ell,j-4)/comb(n,j)
    assert isclose(lhs,rhs)
    # count extensions with invertible H_B, averaged over which four positions were reserved
    filled=sum((x-frozenset(z))|frozenset(p) in law for z in combinations(x,4)
               for p in combinations(allpos-x,r-j+4))
    total+=rhs*filled/(comb(j,4)*comb(n-j,r-j+4))
    for t in range(1,5):
        assert sum(len(x-b)==t for b in allsets)*comb(n,j)==comb(n,r)*comb(k,t)*comb(r,j-t)
assert abs(total-a)<1e-12
data=dict(n=n,k=k,columns=columns,d=d,rank_r_sets=len(bases),all_sets=len(allsets),circuits=len(circuits),
          checked_circuits=len(checkwords),stationarity_error=err,by_bases=a,by_words=total,
          rate_half_distance_exponent=exponent(.5))
print(json.dumps(data,indent=2))
Path(__file__).with_name('check.json').write_text(json.dumps(data,indent=2)+'\n')
