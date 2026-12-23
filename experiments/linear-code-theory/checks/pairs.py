"""Small, exact tests. This file never reads code or data from a server."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import comb
from random import Random


def edges(lo, hi):
    for i in range(lo+1, hi):
        for j in range(lo, i):
            yield i, j


def reference(labels,g):
    # No table. Scan all left edges separately for each right edge.
    m=len(labels)//2
    left=list(edges(0,m))
    out=[]
    for u,v in edges(m,len(labels)):
        same=[(i,j) for i,j in left if labels[i]^labels[j]==labels[u]^labels[v]]
        out.extend((i,j,u,v) for i,j in same[-g:])
    return sorted(out)


def grouped(labels,b,g,high):
    # Enumerates by prefix. Lists are returned solely to verify the enumeration.
    k=len(labels)
    P,size=1<<high,1<<(b-high)
    buckets=[[[] for _ in range(P)] for _ in range(2)]
    for i,x in enumerate(labels):
        buckets[int(i>=k//2)][x//size].append(i)
    left,right,out=[],[],[]
    def group(z,side):
        start,end=((0,k//2),(k//2,k))[side]
        for i in range(start,end):
            for j in buckets[side][(labels[i]//size)^z]:
                if j>=i:
                    break
                yield (labels[i]^labels[j])%size,i,j
    for z in range(P):
        table=[[] for _ in range(size)]
        for suffix,i,j in group(z,0):
            left.append((i,j))
            row=table[suffix]
            if len(row)==g:
                row.pop(0)
            row.append((i,j))
        for suffix,u,v in group(z,1):
            right.append((u,v))
            out.extend((i,j,u,v) for i,j in table[suffix])
    assert sorted(left)==list(edges(0,k//2))
    assert sorted(right)==list(edges(k//2,k))
    return sorted(out)


def check_prefix():
    rng=Random(16122026)
    full=extra=matches=assignments=0
    for k,b in [(6,2),(8,1),(7,1),(9,0)]:
        for labels in product(range(1<<b),repeat=k):
            assignments+=1
            for g in (1,2,4):
                truth=reference(labels,g)
                matches+=len(truth)
                for high in range(b+1):
                    assert truth==grouped(labels,b,g,high)
                    full+=1
    for k in (9,12,17):
        b=5
        for labels in ([0]*k,[i&1 for i in range(k)],list(range(k)),
                       [31-i%3 for i in range(k)],[rng.randrange(1<<b) for _ in range(k)]):
            for g in (1,2,8):
                for high in range(b+1):
                    assert grouped(labels,b,g,high)==reference(labels,g)
                    extra+=1
    return dict(assignments=assignments,exhaustive_comparisons=full,control_comparisons=extra,
                quadruples_in_reference=matches,errors=0)


def check_occupancy():
    data=[]
    for m,b in [(3,1),(4,2),(5,2),(4,3)]:
        N=1<<b
        E=list(edges(0,m))
        L=len(E)
        samples=N**m
        freq=Counter()
        retained={g:Counter() for g in (1,2,3)}
        for labels in product(range(N),repeat=m):
            table=[[] for z in range(N)]
            for i,j in E:
                table[labels[i]^labels[j]].append((i,j))
            freq.update(map(len,table))
            for g in retained:
                for bucket in table:
                    retained[g].update(bucket[-g:])
        def avg(f):
            return F(sum(f(z)*v for z,v in freq.items()),samples*N)
        lam=F(L,N)
        assert avg(lambda z:z)==lam
        assert avg(lambda z:(z-lam)**2)==lam*(1-F(1,N))
        for g,by_edge in retained.items():
            mg=avg(lambda z:min(z,g))
            assert g*lam/(g+1+lam)<=mg<=min(lam,g)
            assert sum(by_edge.values())==mg*samples*N
            assert by_edge[E[-1]]==samples
            data.append(dict(m=m,b=b,g=g,inputs=samples,eta=str(mg/lam),
                       first=str(F(by_edge[E[0]],samples)),last=str(F(by_edge[E[-1]],samples))))
    return data


def check_planted_and_signature():
    # k=6, two parity positions, one bit for the key, one for a signature, tau=0.
    # For every marked information pattern condition on each of the four possible
    # parity outputs. All remaining bits range over their full domain.
    m=3
    n=4**(2*m)
    L=comb(m,2)
    left=list(edges(0,m))
    right=list(edges(m,2*m))
    out=[]
    for g in [1,2]:
        count_M=count_F=total_kept=0
        targeted=Counter()
        successful=Counter()
        for a in product(range(4),repeat=2*m):
            keys=[x&1 for x in a]
            table=[[],[]]
            for i,j in left:
                table[keys[i]^keys[j]].append((i,j))
            total_kept+=sum(min(len(x),g) for x in table)
            valid=set(reference(keys,g))
            assert len(valid)==sum(min(g,len(table[keys[i]^keys[j]])) for i,j in right)
            count_M+=len(valid)
            for i,j in left:
                for h,l in right:
                    z=a[i]^a[j]^a[h]^a[l]
                    targeted[z]+=1
                    if (i,j,h,l) in valid:
                        successful[z]+=1
                        count_F+=(z==0)
        eta=F(total_kept,n*L)
        assert F(count_M,n)==L*F(total_kept,n*2)
        assert 2*count_F==count_M
        for z in range(4):
            assert F(successful[z],targeted[z])==(eta if z%2==0 else 0)
        out.append(dict(k=6,r=2,matrices=n,g=g,M=str(F(count_M,n)),F=str(F(count_F,n)),
                        eta=str(eta),target_positions=L*L))
    return out


def check_window():
    tested=0
    for r in range(3,10):
        for t in range(r+1):
            for b in range(min(3,r-t)+1):
                for ell in range(min(r-b,4)+1):
                    keep=Counter()
                    for key in combinations(range(r),b):
                        if any(i<t for i in key):
                            continue
                        for win in combinations([i for i in range(r) if i not in key],ell):
                            keep[sum(i<t for i in win)]+=1
                    assert sum(keep.values())==comb(r-t,b)*comb(r-b,ell)
                    for tau in range(ell+1):
                        actual=F(sum(v for i,v in keep.items() if i<=tau),sum(keep.values()))
                        pred=F(sum(comb(t,i)*comb(r-b-t,ell-i) for i in range(tau+1)),comb(r-b,ell))
                        assert actual==pred
                        tested+=1
    return dict(cases=tested,errors=0)


def run():
    return dict(prefix=check_prefix(),occupancy=check_occupancy(),
                planted=check_planted_and_signature(),window=check_window())


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

