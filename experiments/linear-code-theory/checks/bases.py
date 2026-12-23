"""Finite checks by integer arithmetic and rational probabilities; no asymptotic inference."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def members(v):
    while v:
        bit=v & -v
        yield bit
        v -= bit


def rank(columns,mask):
    pivots={}
    for u in members(mask):
        x=columns[u.bit_length()-1]
        while x:
            i=x.bit_length()
            if i not in pivots:
                pivots[i]=x
                break
            x ^= pivots[i]
    return len(pivots)


def greedy_table(columns,r):
    n=len(columns)
    all_mask=(1<<n)-1
    ranks=[rank(columns,w) for w in range(1<<n)]
    levels={0:F(1)}
    extensions={}
    for j in range(r):
        nxt=defaultdict(F)
        for partial,p in levels.items():
            choices=[partial|bit for bit in members(all_mask^partial)
                     if ranks[partial|bit]==j+1]
            extensions[partial]=len(choices)
            for y in choices:
                nxt[y]+=p/len(choices)
        levels=dict(nxt)
    assert sum(levels.values())==1
    assert min(levels.values())>=F(1,comb(n,r))
    return levels,ranks,extensions


def start_law():
    # Two repeated columns, one zero column. Direct enumeration of all 7! orders.
    cols=(1,2,4,3,1,2,0)
    n,r=len(cols),3
    greedy,ranks,ext=greedy_table(cols,r)
    observed=Counter()
    for order in permutations(range(n)):
        seen=0
        for j in order:
            if ranks[seen|(1<<j)]>ranks[seen]:
                seen|=1<<j
            if seen.bit_count()==r:
                break
        observed[seen]+=1
    for B,prob in greedy.items():
        assert F(observed[B],factorial(n))==prob
        mean=F(0)
        for order in permutations(list(members(B))):
            density=F(1)
            s=0
            for j,bit in enumerate(order):
                density*=F(n-j,ext[s])
                s|=bit
            mean+=density
        assert mean/factorial(r)==prob*comb(n,r)
    assert min(greedy.values())<max(greedy.values())
    return dict(n=n,r=r,orders=factorial(n),bases=len(greedy),
                low=str(min(greedy.values())),high=str(max(greedy.values())))


def kappa(t):
    return prod((1-F(1,1<<j)) for j in range(1,t+1))


def ordered_transition():
    # Conditional uniformity of both orders is not the same as greedy order.
    cols=(1,2,4,3,1,2,0)
    n,r=len(cols),3
    state,ranks,_=greedy_table(cols,r)
    mask=(1<<n)-1
    greedy_order=Counter()
    for perm in permutations(members(mask)):
        chosen=[]
        free=[]
        partial=0
        for bit in perm:
            if ranks[partial|bit]>ranks[partial]:
                chosen.append(bit)
                partial|=bit
            else:
                free.append(bit)
        greedy_order[(tuple(chosen),tuple(free))]+=1
    level={}
    co=factorial(r)*factorial(n-r)
    for B,p in state.items():
        for P in permutations(members(B)):
            for I in permutations(members(mask^B)):
                level[(P,I)]=p/co
    assert set(greedy_order)==set(level)  # Every ordered B followed by its complement is possible.
    tv=sum(abs(F(greedy_order[z],factorial(n))-p) for z,p in level.items())/2
    assert tv>0  # Same support does not imply the same probability mass.
    for tries in (1,32):
        trans=defaultdict(F)
        direct=defaultdict(F)
        for (P,I),prob in level.items():
            good=[]
            for a in range(r):
                for b in range(n-r):
                    if ranks[sum(P)^P[a]^I[b]]==r:
                        X=list(P)
                        Y=list(I)
                        X[a],Y[b]=Y[b],X[a]
                        good.append((tuple(X),tuple(Y)))
            stay=(1-F(len(good),r*(n-r)))**tries
            raw=F(greedy_order[P,I],factorial(n))
            direct[P,I]+=raw*stay
            trans[P,I]+=prob*stay
            for z in good:
                trans[z]+=prob*(1-stay)/len(good)
                direct[z]+=raw*(1-stay)/len(good)
        assert sum(direct.values())==1 and set(direct)==set(level)
        assert min(direct.values())>=F(1,tries*factorial(n))
        marginal=Counter()
        for (P,I),p in trans.items():
            marginal[sum(P)]+=p
        assert sum(marginal.values())==1
        assert all(p*co==marginal[sum(P)] for (P,I),p in trans.items())
        assert set(trans)==set(level)
    x=[int(j%3==0) for j in range(96)]
    assert all(sum(x[i:i+6]) for i in range(91))
    return dict(n=n,r=r,after_shuffling=len(level),greedy_support=len(greedy_order),
                total_variation=str(tv),caps=[1,32],invariance_error_exact=0,greedy_lower_bound_errors=0,
                contiguous_zero=0,subset_zero=str(F(comb(64,6),comb(96,6))))


def rank_moments():
    # Plant Hx=0, x={0,1,2}, omit column 0 in both completions.
    # Column 0 is determined. Four independent columns, 8^4=4096 matrices.
    n,r=5,3
    left=sum(1<<i for i in (1,2,3))
    right=sum(1<<i for i in (1,2,4))
    nA=nB=nAB=0
    for free in product(range(1<<r),repeat=n-1):
        h=(free[0]^free[1],)+free
        A=rank(h,left)==r
        B=rank(h,right)==r
        nA+=A
        nB+=B
        nAB+=A*B
    total=(1<<r)**(n-1)
    assert F(nA,total)==F(nB,total)==kappa(r)
    assert F(nAB,total)==kappa(r)*kappa(r-(left&right).bit_count())
    return dict(matrices=total,one=str(F(nA,total)),both=str(F(nAB,total)),
                product_if_independent=str(kappa(r)**2))


def basis_walk():
    columns=(211,67,98,55,251,253,203,91,81,94,205,137,164,254)
    n,r=len(columns),8
    all_mask=(1<<n)-1
    k=n-r
    total=comb(n,r)
    law,ranks,ext=greedy_table(columns,r)
    bases=set(law)
    edges={B:[B^x^y for x in members(B) for y in members(all_mask^B)
              if B^x^y in bases] for B in bases}
    assert all(B in edges[C] for B in edges for C in edges[B])
    degrees=Counter(map(len,edges.values()))
    q={d:F(k*r-d,k*r) for d in degrees}
    u={d:sum(q[d]**i for i in range(32)) for d in degrees}
    assert all(1<=v<=32 for v in u.values())
    mu={B:1/u[len(edges[B])] for B in bases}
    def move(x):
        y=defaultdict(F)
        for B,p in x.items():
            d=len(edges[B])
            y[B]+=p*q[d]**32
            out=p*u[d]/(k*r)
            for C in edges[B]:
                y[C]+=out
        return y
    assert move(mu)==mu
    now=law
    for _ in range(4):
        now=move(now)
        assert sum(now.values())==1
        assert min(now.values())>=F(1,32*total)
        assert max(now.values())<=32*max(law.values())
    # Independently enumerate the words using a linear recurrence for the syndrome.
    syndrome=[0]*(1<<n)
    for mask in range(1,1<<n):
        b=mask&-mask
        syndrome[mask]=syndrome[mask^b]^columns[b.bit_length()-1]
    words=[i for i in range(1,1<<n) if syndrome[i]==0]
    assert len(words)==(1<<k)-1
    dist=min(i.bit_count() for i in words)
    circuits=[i for i in words if not any(j!=i and i&j==j for j in words)]
    assert all(ranks[x]==x.bit_count()-1 for x in circuits)
    assert all(any(x&y==y for y in circuits) for x in words)
    # Two independent counts: fixed marked four free indices and two key positions.
    cap,b0=6,2
    short=[w for w in circuits if w.bit_count()<=cap]
    triples=0
    for B in bases:
        seen=set()
        for x in short:
            free=x&~B
            if free.bit_count()==4:
                assert free not in seen
                triples+=comb(r-(x&B).bit_count(),b0)
                seen.add(free)
    by_basis=F(triples,total*comb(k,4)*comb(r,b0))
    by_word=F(0)
    for x in short:
        j=x.bit_count()
        Bs=[sum(bits) for bits in combinations([1<<v for v in range(n)],r)]
        hist=Counter((x&~B).bit_count() for B in Bs)
        for i in range(min(k,j)+1):
            assert F(hist[i],total)==F(comb(k,i)*comb(r,j-i),comb(n,j))
        by_word+=F(comb(r-b0,j-4),comb(n,j))*F(
            sum((x&~B).bit_count()==4 for B in bases),hist[4])
    assert by_basis==by_word
    assert (total,len(bases),dist,len(circuits))==(3003,1144,4,49)
    # For a single-step uniform proposal, measure every up/down probability exactly.
    dual=min(sum((y&v).bit_count()%2 for v in columns) for y in range(1,1<<r))
    nd=0
    for x in (w for w in words if w.bit_count()==dist):
        for B in bases:
            j=(x&~B).bit_count()
            up=sum((x&~C).bit_count()==j+1 for C in edges[B])
            down=sum((x&~C).bit_count()==j-1 for C in edges[B])
            assert up>=(dist-j)*(dual-1-j)
            assert down<=j*r
            nd+=1
    return dict(n=n,k=k,all_sets=total,bases=len(bases),d=dist,dual_d=dual,circuits=len(circuits),
                marked_solutions=len(short),marked_probability=str(by_basis),
                stationary_error_exact=0,iterations=4,edges=sum(map(len,edges.values())),
                start_density_min=float(min(law.values())*total),
                start_density_max=float(max(law.values())*total),drift_inequalities=nd)


def run():
    return dict(greedy=start_law(),orders=ordered_transition(),conditioned=rank_moments(),walk=basis_walk())


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

