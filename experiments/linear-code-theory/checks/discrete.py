"""Integer parameters for the two rectangular enumeration models.
Only counts are evaluated. No lists of words or trajectories are constructed.
"""
from math import comb
from fractions import Fraction as F


def choose(n,k,parts,limit):
    """limit is a cap on the largest list, after reserving matrix and buffer space."""
    assert parts in (2,4) and 0<k<n
    r=n-k
    # A deterministic proxy for the unknown distance. Its finite value is not a guarantee.
    j=next(d for d in range(1,n//2+1) if comb(n,d)>=1<<r)
    sizes=[(k+i)//parts for i in range(parts)]
    assert sum(sizes)==k
    candidates=[]
    for w in range(1,min(j//parts,k//(2*parts))+1):
        i=parts*w
        lengths=[comb(a,w) for a in sizes]
        V=max(lengths)
        if V>limit:
            continue
        b=(parts//2)*(V-1).bit_length()
        if r-b<j-i:
            continue
        mass=comb(r-b,j-i)
        for x in lengths:
            mass*=x
        proxy=F(V**(parts//2)*comb(n,j),mass)
        candidates.append((proxy,w,V,b))
    if not candidates:
        raise ValueError('No admissible type for this length and list cap.')
    proxy,w,V,b=min(candidates)
    return dict(n=n,k=k,parts=parts,d_proxy=j,max_list=limit,per_part=w,total=parts*w,
                largest=V,projection=b,n_options=len(candidates),proxy=str(proxy))


def run():
    rows=[]
    for n,k in ((96,48),(144,55),(256,128),(512,256),(1024,512)):
        for m in (2,4):
            for cap in (n,n*n,1<<32):
                x=choose(n,k,m,cap)
                j=x['d_proxy']
                assert comb(n,j-1)<1<<(n-k)<=comb(n,j)
                assert x['total']<=j and x['largest']<=cap
                assert x['projection']%(m//2)==0
                rows.append(x)
            assert all(F(a['proxy'])>=F(b['proxy']) for a,b in zip(rows[-3:-1],rows[-2:]))
    return rows


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))

