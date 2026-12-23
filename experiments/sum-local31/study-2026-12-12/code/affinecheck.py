"""Independent finite tests for the constructions in localentropy.pdf."""
from itertools import product,combinations_with_replacement
from math import prod
from collections import Counter
from fractions import Fraction as F
import random,sys
import affinesearch as a

def assert_flat_counts():
    rng=random.Random(222441)
    kinds=[((1,2),),((1,1),(2,2),(3,1)),((1,1),(2,1),(4,1),(7,1))]
    total=0
    for kind in kinds:
        for extended in [False,True]:
            actions=a.actions(kind,extended)
            for blocks in (1,2,3):
                loc=a.LocalCounts(blocks,actions,blocks*len(kind))
                costs=[i for i,v in enumerate(actions) for _ in v]
                counts=Counter(sum(costs[j]for j in t)for t in combinations_with_replacement(range(len(costs)),blocks))
                assert counts==loc.options
                for c in counts:
                    schedule=loc.draw(c,rng)
                    assert len(schedule)==blocks and sum(len(q)for q,v in schedule)==c
                total+=sum(counts.values())
    g=tuple((x,2)for x in range(1,15))
    assert tuple(sum(map(len,a.actions(g,ext)))for ext in [False,True])==(305,307)
    print(total,'small histograms and both 4-bit action families verified')

def assert_hierarchy():
    rng=random.Random(25561)
    n=0
    for p in (1,2,3,4):
        for j in range(40):
            cols=[v for v in range(1,1<<p)for _ in range((v.bit_count()==1)+rng.randrange(3))]
            if p==4 and not j:cols=list(range(1,15))*2
            kind=tuple(sorted(Counter(cols).items()))
            q=a.optimal(kind);b=[10**9]*(p+1)
            for cell in a.flats(tuple((i,1) for i in range(1,1<<p))):
                for _,v in cell:
                    support=sum(any(a.dot(x,t)for t in v)for x in cols)
                    b[len(v)]=min(b[len(v)],support)
            assert all(len(cols)-z==b[p-i]for i,(z,_)in enumerate(q))
            if p==4 and not j:assert b==[0,14,22,26,28]
            n+=1
    print(n,'inner-code hierarchies checked by direct subspace enumeration')

def assert_rank_formula():
    cases=0
    for d in range(1,4):
        c=prod(1-F(1,2**t)for t in range(1,d+1))
        for j in range(d+1):
            # Two rank-d lists with j common columns, no other relations.
            hits=0;total=1<<(d*(2*d-j))
            for q in product(range(1<<d),repeat=2*d-j):
                if len(a.span_basis(q[:d]))<d:continue
                if len(a.span_basis(q[:j]+q[d:]))==d:hits+=1
            assert F(hits,total)==c*c/prod(1-F(1<<t,1<<d)for t in range(j))
            cases+=total
    print(cases,'paired rank configurations matched exactly')

def building_blocks():
    # A circuit with no shorter dependency, and pairs of repetitions.
    for p in (2,3,4,5):
        g=[1<<i for i in range(p)]+[(1<<p)-1]
        assert len(a.groups(g,p))==p+1
        assert len(a.groups(g,p+1))==1
    cols=list(range(1,15))*2
    assert len(a.groups(cols+[0],3))==1
    g1=[i<<1 for i in cols[:14]]
    g2=[j^1 for j in g1]
    g3=[i<<5 for i in g1]
    g4=[j^1 for j in g3]
    lifted=g1+g2+g3+g4+[1]
    assert len(set(lifted))==len(lifted)
    assert sum(a.dot(v,1)for v in lifted)==29
    for x in range(1,1<<10,2):assert sum(a.dot(v,x)for v in lifted)==29
    print('circuit recovery and common-bit extension checked')

def directopt(cols,k):
    if k==0:return 0
    return max(sum(v in A and v!=0 for v in cols)for forms in a.combinations(set(cols),k)
        if len(a.span_basis(forms))==k
        for A in [set(a.inside(forms,u) for u in range(1<<k))])
def random_codes():
    rng=random.Random(864201)
    trials=checked=0
    for i in range(136):
        n=rng.randrange(2,13);h=[rng.randrange(1<<n)for _ in range(rng.randrange(1,n+1))]
        if i%7==0:h+=[0,h[-1]]
        if i%23==0:h=[0]
        if i%29==0:h=[1<<j for j in range(n)]
        exact=[u for u in range(1,1<<n)if all((u&row).bit_count()%2==0 for row in h)]
        g=list(a.null(h,n));k=len(g);C=a.columns(g,n)
        assert 1<<k==1+len(exact)
        for tag in ('support','physical','linear','shuffle'):
            s=a.run(h,n,5,tag,4,3,i+993)
            assert s['k']==k
            if exact:
                x=sum(1<<(j-1)for j in s['support'])
                assert x in exact and x.bit_count()==s['weight']>=min(v.bit_count()for v in exact)
            else:assert s['status']=='trivial_kernel'
            trials+=1
        if k:
            # Dimension of the ambient action and cost of selecting q forms.
            b=[a.component(x) for x in a.groups(C,4) if len(a.span_basis(t for t,_ in x))<=4]
            if b and sum(len(v)for _,v in b)<=8:
                parent=[];shift=0
                for kind,rep in b:
                    parent.extend(c<<shift for c,r in kind for _ in range(r))
                    shift+=len(rep)
                q=rng.randrange(shift+1)
                res=a.Allocation(b,q)
                assert res.value==directopt(parent,q)
                checked+=1
            forms=[(c,rng.randrange(2))for c in rng.sample(C,k)]
            w,x,d=a.solve(forms,C,g,rng)
            assert d==k-len(a.span_basis(t for t,b in forms))
            assert all(v in exact for v in w)
            if not d:
                msg=next(t for t in range(1<<k)if a.inside(g,t)==x)
                assert all(a.dot(msg,t)==b for t,b in forms)
    print(trials,'solver runs vs exhaustive binary kernel checks,',checked,'allocations by independent enumeration')
if __name__=="__main__":
    if not __debug__:raise SystemExit('Do not disable assertions.')
    assert_flat_counts();assert_hierarchy();building_blocks();random_codes()
    if '--full'in sys.argv:assert_rank_formula()
