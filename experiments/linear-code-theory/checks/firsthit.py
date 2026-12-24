"""Finite first-hit law on the small [14,6,4] test code. Integer sums only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb,factorial
from bases import members,greedy_table


COLS=(211,67,98,55,251,253,203,91,81,94,205,137,164,254)


def make():
    r=8
    n=len(COLS)
    k=n-r
    all_bits=(1<<n)-1
    initial,ranks,_=greedy_table(COLS,r)
    bases=sorted(initial)
    ix={B:i for i,B in enumerate(bases)}
    syndromes=[0]*(1<<n)
    for u in range(1,1<<n):
        x=u&-u
        syndromes[u]=syndromes[u^x]^COLS[x.bit_length()-1]
    words=[x for x in range(1,1<<n) if syndromes[x]==0]
    dist=min(x.bit_count() for x in words)
    short=[x for x in words if x.bit_count()==dist]
    active={B:[x for x in short if x&B==0] for B in bases}
    assert Counter(map(len,active.values()))=={0:1028,1:116}
    adj=[[ix[B^u^v] for u in members(B) for v in members(all_bits^B) if (B^u^v) in ix]
         for B in bases]
    D=r*comb(k,3)*factorial(3)
    modes=((0,1),(1,1),(1,2),(1,3))
    ways={cfg:[0]*len(bases) for cfg in modes}
    charges={cfg:[F(0)]*len(bases) for cfg in modes}
    for t,B in enumerate(bases):
        free=list(members(all_bits^B))
        basis=list(members(B))
        # Invert H_B by a bijection on the 256 subsets of B.
        expansion={0:0}
        for u in basis:
            c=COLS[u.bit_length()-1]
            expansion.update({s^c:p|u for s,p in expansion.items()})
        assert len(expansion)==1<<r
        A={u:expansion[syndromes[u]] for u in free}
        assert all(syndromes[f^A[f]]==0 for f in free)
        # Full pass, no early return. b=1 has L0=3 for constant labels,
        # and L0=1 otherwise. Only the number of 1-labels on the left matters.
        charges[0,1][t]=F(3+3+1+2*3)
        for pos in basis:
            one=sum(bool(A[x]&pos) for x in free)
            for j in range(4):
                number=comb(one,j)*comb(k-one,3-j)
                if not number:
                    continue
                l0=3 if j in (0,3) else 1
                r0=3 if one-j in (0,3) else 1
                for g in (1,2,3):
                    M=r0*min(g,l0)+(3-r0)*min(g,3-l0)
                    charges[1,g][t]+=F(number*(3+3+2+2*M),r*comb(k,3))
        if not active[B]:
            continue
        target=active[B][0]
        for order in permutations(free,3):   # right-hand order does not affect a full pass
            left=sum(order)
            e=left&target
            if e.bit_count()!=2:
                continue
            other=e^target
            check=A[other&-other]^A[other^(other&-other)]
            assert check==A[e&-e]^A[e^(e&-e)]  # full systematic word is the target
            pairs=[(order[i]|order[j],A[order[i]]^A[order[j]]) for i in range(3) for j in range(i)]
            for pos in basis:
                for b,g in modes:
                    same=[edge for edge,z in pairs if not ((z^check)&(pos if b else 0))]
                    ways[b,g][t]+=int(e in same[-g:])
        assert ways[0,1][t]==D//5
        assert ways[1,3][t]==D*3//5
        assert ways[0,1][t]<=ways[1,1][t]<=ways[1,2][t]<=ways[1,3][t]
    return r,k,adj,D,ways,charges


def law(adj,degree,D,weight,cost,P=4):
    nB=len(adj)
    # Initially one unit at every basis. Rescale integer masses after each filtering and move.
    mass=[1]*nB
    total=nB
    survival=[F(1)]
    cost_block=F(0)
    for i in range(P):
        cost_block+=sum(u*z for u,z in zip(mass,cost))/total
        fail=[u*(D-z) for u,z in zip(mass,weight)]
        total*=D
        survival.append(F(sum(fail),total))
        if i==P-1:
            break
        mass=[(degree-len(adj[j]))*fail[j]+sum(fail[q] for q in adj[j]) for j in range(nB)]
        assert sum(mass)==degree*sum(fail)
        total*=degree
    p=F(sum(weight),D*nB)
    assert 1-survival[1]==p
    # Joint success at the first two visits is a direct count on ordered edges plus self-loops.
    joint=F(sum(z*((degree-len(adj[j]))*z+sum(weight[q] for q in adj[j]))
                for j,z in enumerate(weight)),nB*D*D*degree)
    assert 1-survival[2]==2*p-joint
    pblock=1-survival[-1]
    assert pblock<1-(1-p)**P<P*p
    # Independent block restarts give these exact mean and median, measured in visits.
    mean=sum(survival[:-1])/pblock
    def tail(j):
        a,b=divmod(j,P)
        return survival[-1]**a*survival[b]
    median=1
    while tail(median)>F(1,2):
        median+=1
    assert tail(median-1)>F(1,2)>=tail(median)
    return dict(visit=str(p),two_successes=str(joint),block=str(pblock),
                independent_block=str(1-(1-p)**P),survival=list(map(str,survival)),
                median=median,mean=str(mean),independent_mean=str(1/p),
                full_pass_charge=str(cost_block/pblock),expected_starts=str(1/pblock),
                expected_proposals=str(mean-1/pblock),
                ever_on_frozen_basis=str(F(sum(z>0 for z in weight),nB)))


def run():
    r,k,adj,D,ways,cost=make()
    table={f'{b},{g}':law(adj,r*k,D,v,cost[b,g]) for (b,g),v in ways.items()}
    for key,row in table.items():
        b=int(key.split(',')[0])
        row['mean_M_total']=str((F(row['full_pass_charge'])-(6+2**b)*F(row['mean']))/2)
    A,B=table['1,2'],table['1,3']
    slope=F(B['mean_M_total'])-F(A['mean_M_total'])
    crossing=8*(F(A['mean'])-F(B['mean']))/slope
    assert 2<crossing<3
    # Verify the count of charged comparisons by direct enumeration of all six-bit blocks.
    from itertools import product
    for z in product(range(2),repeat=6):
        for g in (1,2,3):
            l0=3 if len(set(z[:3]))==1 else 1
            r0=3 if len(set(z[3:]))==1 else 1
            L=[x^y for x,y in combinations(z[:3],2)]
            R=[x^y for x,y in combinations(z[3:],2)]
            M=sum(min(g,L.count(x)) for x in R)
            assert M==r0*min(g,l0)+(3-r0)*min(g,3-l0)
    return dict(bases=len(adj),active=116,orders_per_active=D,block_length=4,
                comparison_cases=192,comparison_break_even=str(crossing),table=table)


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

