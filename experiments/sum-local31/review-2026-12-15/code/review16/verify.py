"""Independent finite checks for the saved Dec 16 draft. Python 3.11+, standard library.
No input files, network, solver, or server jobs. Run with python3 -B verify.py.
The test oracle stores full reference tables and coverage bitmaps only for comparison.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb, exp, factorial, fsum, log2, prod
import json
from random import Random
assert __debug__, "Checks must be enabled"


def greedy():
    """Direct enumeration vs telescoping formula, plus exact detailed balance."""
    col = (1, 2, 4, 8, 3, 5, 9, 14)
    n, r = len(col), 4
    k = n-r
    freq = Counter()
    for p in permutations(range(n)):
        span, chosen = {0}, []
        for j in p:
            if col[j] not in span:
                chosen.append(j)
                span |= {v ^ col[j] for v in span}
                if len(chosen) == r:
                    break
        assert len(chosen)==r
        freq[frozenset(chosen)] += 1
    law = {b:F(count, factorial(n)) for b,count in freq.items()}
    assert sum(law.values()) == 1
    for b, actual in law.items():
        avg = F()
        for perm in permutations(b):
            span, ratio = {0}, F(1)
            for step, j in enumerate(perm):
                m = sum(v not in span for v in col)
                ratio *= F(n-step, m)
                span |= {v ^ col[j] for v in span}
            avg += ratio
        assert avg / factorial(r) == actual * comb(n, r)
    adj = {b:[s for s in law if len(b-s)==1] for b in law}
    for proposals in (1, 32):
        u = {b:sum(F(k*r-len(nb), k*r)**j for j in range(proposals)) for b,nb in adj.items()}
        mu = {b:1/u[b] for b in law}
        nxt = defaultdict(F)
        for b,nb in adj.items():
            jump = u[b]/(k*r)
            for other in nb:
                assert mu[b]*jump==mu[other]*u[other]/(k*r)
                nxt[other] += mu[b]*jump
            nxt[b] += mu[b]*(1-len(nb)*jump)
        assert nxt==mu
    return dict(n=n,r=r,orders=factorial(n),bases=len(law),
                min_relative_to_uniform=float(min(law.values())*len(law)),
                max_relative_to_uniform=float(max(law.values())*len(law)),balance=[1,32])


def occupancy():
    """Exhaust all left labels. A uniformly placed distinguished pair has mean retention eta."""
    m, N = 4, 4
    edges = [(i,j) for i in range(m) for j in range(i)]
    L = len(edges)
    dist, first, last = Counter(), 0, 0
    retained = Counter()
    for x in product(range(N), repeat=m):
        keys = [x[i]^x[j] for i,j in edges]
        dist.update([keys.count(z) for z in range(N)])
        first += int(keys[0] not in keys[1:])
        last += 1
        for g in (1,2,3,L):
            retained[g] += sum(keys[i+1:].count(z)<g for i,z in enumerate(keys))
    den=N**(m+1)
    avg = F(sum(z*v for z,v in dist.items()),den)
    var = sum((z-avg)**2*v for z,v in dist.items())/den
    assert avg==F(L,N) and var==avg*(1-F(1,N))
    for g,num in retained.items():
        capped = F(sum(min(g,z)*v for z,v in dist.items()),den)
        assert capped/avg == F(num,N**m*L)
    return dict(labelings=N**m,mean=str(avg),variance=str(var),first_fifo_g1=str(F(first,N**m)),
                last_fifo_g1=str(F(last,N**m)),mean_retention={g:str(F(t,N**m*L)) for g,t in retained.items()})


def windows(r,h,b,ell,gap,tau,exhaust=False):
    """Uniform parity support of size h. Count window passes and starts of runs of passes."""
    assert gap>=b+1 and 0<=tau<ell and r>gap+ell
    def C(n,k):
        return comb(n,k) if 0<=k<=n else 0
    den = C(r,h)
    starts = r-gap-ell+1
    a=sum(C(ell,s)*C(r-b-ell,h-s) for s in range(tau+1))
    adj=sum(C(ell-1,s)*C(r-b-ell-2,h-s-x-y)
            for x,y in product(range(2),repeat=2) for s in range(tau+1-max(x,y)))
    keyonly=C(r-b,h)
    p, both = F(a,den), F(adj,den)
    upper = min(F(1), p + (starts-1)*(p-both))
    # No run of b zeros in the initial m positions. Bound all s+1 gaps by b-1.
    m = starts+b-1
    no_key=0
    for s in range(max(0,h-r+m), min(h,m)+1):
        count=sum((-1)**j*C(s+1,j)*C(m-j*b,s) for j in range(min((m-s)//b,s+1)+1))
        no_key += count*C(r-m,h-s)
    exact = None
    if exhaust:
        singles = [0]*starts
        neighbors = [0]*(starts-1)
        no, ok = 0, 0
        for pos in combinations(range(r),h):
            x = set(pos)
            key = [x.isdisjoint(range(i,i+b)) for i in range(starts)]
            good = [v and len(x.intersection(range(i+gap,i+gap+ell)))<=tau for i,v in enumerate(key)]
            no += int(not any(key))
            ok += int(any(good))
            for i,v in enumerate(good):
                singles[i] += v
                if i: neighbors[i-1] += v and good[i-1]
        assert singles==[a]*starts and neighbors==[adj]*(starts-1)
        assert no==no_key and F(ok,den)<=upper
        exact = ok/den
    return dict(population=r,ones=h,key=b,filter_length=ell,tau=tau,offsets=starts,
                support_patterns_exhausted=den if exhaust else 0,
                pass_key=keyonly/den,pass_filter_given_key=a/keyonly,pass_both=float(p),
                adjacent_both=float(both),no_usable_key=no_key/den,
                no_usable_key_and_filter_lower=float(1-upper),
                any_offset_upper=float(upper),exact_if_exhausted=exact,
                at_least_one_with_fresh_subsets=1-(1-float(p))**starts)


def partition(labels, P):
    buckets = [[] for _ in range(P)]
    for i,v in enumerate(labels):
        buckets[v & (P-1)].append(i)
    return buckets


def by_group(labels, buckets, z, P):
    # Place the low bits first in the key. Any fixed partition of key bits works.
    mask=P-1
    shift=P.bit_length()-1
    for i,x in enumerate(labels):
        for j in buckets[(x & mask)^z]:
            if j>=i:
                break
            yield i,j,(x^labels[j])>>shift


def equality(labels,b,g,P,sig=None):
    """Compare every stored pair, every right query and the set of compared IDs.
    Full memory on the reference side and flags for test coverage are test-only.
    The compact side uses P vertex buckets for each half and N/P short queues."""
    N = 1<<b
    assert P&(P-1)==0 and N%P==0
    split=len(labels)//2
    lhs,rhs=labels[:split],labels[split:]
    direct = [[] for _ in range(N)]
    for i,x in enumerate(lhs):
        for j in range(i):
            key=x^lhs[j]
            direct[key].append((i,j))
    expected = [q[-g:] for q in direct]
    all_m = sum(len(expected[x^rhs[j]]) for i,x in enumerate(rhs) for j in range(i))
    left_groups,right_groups = (partition(v,P) for v in (lhs,rhs))
    seen=bytearray(comb(len(rhs),2))
    left_count=total=passed=0
    for z in range(P):
        small = [deque(maxlen=g) for _ in range(N//P)]
        for i,j,s in by_group(lhs,left_groups,z,P):
            small[s].append((i,j))
            left_count+=1
        for s,q in enumerate(small):
            assert list(q)==expected[s*P+z]
        for i,j,s in by_group(rhs,right_groups,z,P):
            pos=i*(i-1)//2+j
            assert not seen[pos]
            seen[pos]=1
            key=rhs[i]^rhs[j]
            assert key==s*P+z
            assert list(small[s])==expected[key]
            total+=len(small[s])
            if sig is not None:
                y=sig[split+i]^sig[split+j]
                # Equality of IDs already implies equality for every deterministic filter.
                passed+=sum((y^sig[u]^sig[v]).bit_count()<=15 for u,v in small[s])
    assert left_count==comb(len(lhs),2) and all(seen) and total==all_m
    return total,passed


def toy_tables():
    count=0
    for labels in product(range(4), repeat=6):
        for g in (1,2,3):
            equality(labels,2,g,2)
            count+=1
    return dict(labelings=4**6,depths=[1,2,3],comparisons_of_passes=count)


def old_matrix():
    """Rebuild area26-1200-600-00 using the published seed, then natural-order systematic columns."""
    rng = Random(15056076294659786995)
    raw = ''.join(format(rng.getrandbits(1200),'01200b')+'\n' for _ in range(600)).encode()
    digest = sha256(raw).hexdigest()
    assert digest=='05de082a57a84cd23aa060ee2b03e2988825571babb285fb8eac3aca7fee851d'
    original=[int(v[::-1],2) for v in raw.splitlines()]
    rows=original.copy()
    pivots,free=[],[]
    for j in range(1200):
        i=len(pivots)
        pivot=next((x for x in range(i,600) if rows[x]>>j&1),None)
        if pivot is None:
            free.append(j)
            continue
        pivots.append(j)
        rows[i],rows[pivot]=rows[pivot],rows[i]
        for h in range(600):
            if h!=i and rows[h]>>j&1:
                rows[h]^=rows[i]
    assert len(pivots)==len(free)==600
    vectors=[]
    for j in free:
        z=sum(((row>>j)&1)<<i for i,row in enumerate(rows))
        x=(1<<j) | sum(((z>>i)&1)<<p for i,p in enumerate(pivots))
        assert all((h&x).bit_count()%2==0 for h in original)
        vectors.append(z)
    checks=[]
    for ii in range(16):
        shift=536*ii//15
        labels=[(x>>shift)&2047 for x in vectors]
        sig=[(x>>(shift+16))&((1<<48)-1) for x in vectors]
        matches,passing=equality(labels,11,16,512,sig)
        checks.append([shift,matches,passing])
    total=sum(v[1] for v in checks)
    assert total/16==709998.25
    return dict(id='area26-1200-600-00',matrix_sha256=digest,windows=len(checks),
                pairs_per_half=comb(300,2),g=16,P=512,b=11,direct_slots=32768,suffix_slots=64,
                total_matched_ids=total,mean=total/len(checks),passed=sum(v[2] for v in checks),
                offset_M_F=checks)


def constants():
    def h(x):
        return -x*log2(x)-(1-x)*log2(1-x)
    lo,hi=0.,.5
    for _ in range(80):
        mid=(lo+hi)/2
        if h(mid)<.5: lo=mid
        else: hi=mid
    def point(q,g):
        theta=-log2(1-q)
        l,r=0.,64.
        for _ in range(80):
            z=(l+r)/2
            pmf=[exp(-z)*z**i/factorial(i) for i in range(g)]
            m=g-fsum((g-i)*val for i,val in enumerate(pmf))
            if z*fsum(pmf)/m>1-theta: l=z
            else: r=z
        return dict(q=q,theta=theta,E0=.5*(1-h(q)),doubling=2*(1-q),
                    g=g,stationary_z_constant_cost=z,slots_per_L=g/z)
    return dict(delta=mid,min_g1=point(2*mid,1),threshold_225_g16=point(225/600,16),
                background48=sum(comb(48,i) for i in range(16))/2**48)


def hypothetical():
    """Arithmetic only for the unproved roadmap expression. No claim of an algorithm."""
    with localcontext() as ctx:
        ctx.prec = 48
        def h(x):
            return -(x*x.ln()+(1-x)*(1-x).ln())/D(2).ln()
        def inv(y):
            lo,hi=D(0),D('.5')
            for _ in range(148):
                mid=(lo+hi)/2
                if h(mid)<y: lo=mid
                else: hi=mid
            return mid
        rho=D('.5')
        p=D('.000009')
        d=inv(rho)
        a=rho*h(p/(2*rho))
        q=(d-p)/rho
        y=inv(1-a/rho)
        assert q<2*y*(1-y)
        loss=rho*(h(y)-q-(1-q)*h((y-q/2)/(1-q)))
        base=rho*(1-h(d/rho))
        candidate=rho*(1-h(q))-rho*h(p/rho)+3*a/2+max(0,loss-p)
        return {k:str(v) for k,v in dict(p=p,base=base,candidate=candidate,
            tentative_difference=base-candidate,pn4096=p*4096).items()}


def check():
    return dict(greedy=greedy(),occupancy=occupancy(),constants=constants(),hypothetical=hypothetical(),
                toy_windows=windows(14,5,2,5,3,1,True),actual_windows=windows(600,221,11,48,16,15),
                toy_tables=toy_tables(),archived_case=old_matrix())


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
