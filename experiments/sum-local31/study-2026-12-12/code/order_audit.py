"""Independent finite tests for the column-order constructions in orders.pdf."""
from itertools import permutations,combinations,combinations_with_replacement
from math import comb,factorial
from collections import Counter
import random,json
from functools import lru_cache
import ordsearch as ref
from ordercert import CASES,flats
def distributions():
    count=0
    for name in ('bits','triple','even4','H7'):
        col=CASES[name];p=max(col).bit_length()
        kind,rep=ref.component([(x,1)for x in col])
        acts=ref.actions(kind,'zero')
        assert len(acts)==p+1
        # Compare to all subsets of physical coordinates, with duplicate
        # zero sets identified through their common kernel.
        expected=set((A,p-r)for A,r,s in flats(p,col).values())
        actual=[]
        for j,L in enumerate(acts):
            for B,v in L:
                assert v==0
                A=tuple(x for x in range(1<<p)if all(not ref.dot(x,ref.inside(rep,b))for b in B))
                actual.append((A,p-j))
        assert set(actual)==expected and len(actual)==len(expected)
        for t in (1,2,3):
            loc=ref.LocalCounts(t,acts,t*p)
            counts=Counter(sum(p-q[1] for q in v)for v in combinations_with_replacement(actual,t))
            assert counts==loc.options
            count+=sum(counts.values())
    print(count,'histograms of zero sets checked against subsets and multiplicities')
def clocks(cols):
    # Enumerate physical arrivals, then independently count by deleting
    # a last column. Record rank, prefix size, and retained forms.
    n=len(cols);allbits=(1<<n)-1
    @lru_cache(None)
    def rank(mask):return len(ref.span_basis(cols[j]for j in ref.bits(mask)))
    @lru_cache(None)
    def greedy(mask):
        if not mask:return Counter({0:1})
        C=Counter()
        for i in ref.bits(mask):
            old=mask^(1<<i);z=1<<i if rank(mask)>rank(old)else 0
            for b,w in greedy(old).items():C[b|z]+=w
        assert sum(C.values())==factorial(mask.bit_count())
        return C
    # Probability of the prefix S with last position i equals
    # 1/( |S| * binom(n,|S|) ). Only coloops can be last increases.
    model=Counter();scan=Counter()
    for mask in range(1,1<<n):
        j=rank(mask);s=mask.bit_count()
        for i in ref.bits(mask):
            old=mask^(1<<i)
            if rank(old)==j:continue
            for b,w in greedy(old).items():model[j,s,b|1<<i]+=w*factorial(n-s)
    for perm in permutations(range(n)):
        b=0;z={}
        for s,i in enumerate(perm,1):
            if ref.add(z,cols[i]):b|=1<<i;scan[len(z),s,b]+=1
    assert model==scan and sum(scan.values())==rank(allbits)*factorial(n)
    return factorial(n)
def oracle():
    # The full set of systematic rows attainable in all greedy orders is
    # exactly the circuit family of the check matrix on a binary code.
    rng=random.Random(938314)
    ntest=0
    for n in range(1,10):
        for j in range(20):
            rows=[rng.randrange(1<<n)for _ in range(rng.randrange(n+1))]
            G=list(ref.null(rows,n));k=len(G);C=ref.columns(G,n)
            K=[x for x in range(1,1<<n)if all(not ref.dot(h,x)for h in rows)]
            minimal={x for x in K if not any(t!=x and (x&t)==t for t in K)}
            allrows=set()
            for S in combinations(C,k):
                words,val,missing=ref.solve([(v,0)for v in S],C,G,rng)
                allrows.update(words);ntest+=1
                assert not val and len(words)==k
            assert allrows==minimal
            for mode in ('shuffle','order','whole','support','distinct'):
                out=ref.run(rows or [0],n,rounds=3,mode=mode,max_circuit=4,seed=j)
                if not K:assert out['weight']==None;continue
                ans=sum(1<<(i-1)for i in out['support'])
                assert ans in minimal and ans.bit_count()==out['weight']
                assert out['checks']%k==0 and 1<=out['checks']//k<=3
    print(ntest,'selected subsets checked, all attainable systematic rows equal all circuits on 180 codes')
def main():
    distributions()
    L=[CASES[n]for n in ('triple','even4','even5','even6','short6','H7','H8','simplex7')]
    L.append([1,1,1,2,3,4,8,12])
    L.append([1,2,3,4,8,12])
    print(sum(clocks(v)for v in L),'orders checked by direct permutation and exact prefix count')
    oracle()
if __name__=="__main__":main()
