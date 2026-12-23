"""Small exact checks of the adaptive bit-reading argument.
Each observed entry is a bit of the raw matrix. This module does not measure time.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from certify import I, h


def query_fraction():
    delta=I('0.1875')
    lo=I('0.53508143329847')
    hi=I('0.53508143329849')
    u=lo*h(delta/lo)-I('0.5')
    v=hi*h(delta/hi)-I('0.5')
    assert u.r<0<v.l
    return dict(delta='3/16', alpha='1/2', root=[lo.bounds()[0],hi.bounds()[1]],
                left_sign=u.bounds(),right_sign=v.bounds())


def light_rows():
    # A fully enumerated tree, 3 rows of 5 bits, adaptive addresses.
    # The initial four accesses depend on the observed entries. The next three
    # accesses may switch rows. A support is counted if it closes in a light
    # row for the FIRST time, with or without a previous heavy-row closure.
    n,r,limit,w=5,3,3,2
    words=tuple(x for x in range(1,1<<n) if x.bit_count()<=w)
    observed=Counter()
    groups=defaultdict(int)
    conditional={}
    for H in product(range(1<<n),repeat=r):
        bits=[0]*r
        columns=[0]*r
        trace=0
        closed=set()
        for time in range(1,8):
            i=0 if time<=4 else 1+(trace&1)
            j=(trace+2*time+1)%n
            while columns[i]>>j&1:
                j=(j+1)%n
            columns[i]|=1<<j
            entry=(H[i]>>j)&1
            bits[i]|=entry<<j
            trace=2*trace+entry
            heavy=tuple(u for u in range(r) if columns[u].bit_count()>limit)
            key=(time,trace,tuple(H[u] for u in heavy))
            groups[key]+=1
            light=[u for u in range(r) if u not in heavy]
            # closed depends only on the trace of addresses. Mark ALL first
            # light closures, even if a known parity makes the word impossible.
            new=[] if i in heavy else [x for x in words if x not in closed and not x&~columns[i]]
            closed.update(new)
            for x in new:
                if all(not (x&y).bit_count()%2 for y in H):
                    observed[key]+=1
            if key not in conditional:
                viable=0
                for x in new:
                    assert all(x&~columns[u] for u in light if u!=i)
                    viable+=all((H[u]&x).bit_count()%2==0 for u in heavy+(i,))
                conditional[key]=Q(viable,2**(len(light)-1))
        # A guess whose support has not closed in any light row.
        residual=[x for x in words if x not in closed]
        x=residual[trace%len(residual)]
        assert all(x&~columns[u] for u in light)
        key=(8,trace,tuple(H[u] for u in heavy))
        groups[key]+=1
        observed[key]+=all((x&y).bit_count()%2==0 for y in H)
        conditional[key]=Q(all((H[u]&x).bit_count()%2==0 for u in heavy),2**len(light))
    for key,p in conditional.items():
        assert Q(observed[key],groups[key])==p
    assert set(groups)==set(conditional)
    return dict(n=n,r=r,m=limit,w=w,matrices=2**(n*r),
                transcripts_with_heavy_rows=len(groups),
                positive_conditionals=sum(p>0 for p in conditional.values()),
                closure_total=sum(value for key,value in observed.items() if key[0]<8),
                final_guesses=sum(value for key,value in observed.items() if key[0]==8),
                mismatches=0)


def tuple_count():
    # Count ordered independent tuples directly, then via the rank of their span.
    n,w=4,2
    V=[x for x in range(1,1<<n) if x.bit_count()<=w]
    def indep(a):
        span={0}
        for x in a:
            if x in span:
                return False
            span.update([x^y for y in span])
        return True
    tuples={l:[s for s in product(V,repeat=l) if indep(s)] for l in (1,2,3)}
    cases=0
    totals={}
    for h0 in (1,2):
        count=Counter()
        for rows in product(range(1<<n),repeat=h0):
            X={x for x in V if all((x&v).bit_count()%2==0 for v in rows)}
            for l,T in tuples.items():
                found=sum(all(x in X for x in item) for item in T)
                if len(X)>2**l:
                    assert found*2**l>=len(X)**l
                count[l]+=found
                cases+=1
        for l,T in tuples.items():
            assert count[l]==len(T)*2**(h0*(n-l))
            totals[f'{h0},{l}']=count[l]
    return dict(cases=cases,independent={str(i):len(T) for i,T in tuples.items()},
                totals=totals,mismatches=0)


def run():
    return dict(threshold=query_fraction(),adaptive=light_rows(),tuples=tuple_count())


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

