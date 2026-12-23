"""Standalone cross-check of Section 07. Decimal arithmetic and two independent optimizers.
The computation checks the formula numerically. Its proof needs the stated enumeration model."""
from decimal import Decimal as D,localcontext
from math import comb,log2
from itertools import product
import json
assert __debug__


def h(x):
    return -(x*x.ln()+(1-x)*(1-x).ln())/D(2).ln() if x and x!=1 else D(0)


def inv(z):
    lo,hi=D(0), D('0.5')
    for _ in range(133):
        m=(lo+hi)/2
        if h(m)<z: lo=m
        else: hi=m
    return (lo+hi)/2


def compute():
    with localcontext() as c:
        c.prec=44
        half=D('.5')
        delta=inv(half)
        def a(p):
            return h(2*p)/4
        def hp(q):
            return ((1-q)/q).ln()/D(2).ln()
        def slope(p):
            q=(delta-p)/(half-a(p))
            return hp(q)-hp(2*p)/2*(1+(1-q).ln()/D(2).ln())
        def exponent(p,mu):
            scale=half-min(a(p),2*mu)
            return scale*(1-h((delta-p)/scale))
        lo,hi=D(0),delta
        for _ in range(133):
            t=(lo+hi)/2
            if slope(t)>0: hi=t
            else: lo=t
        p0=(lo+hi)/2
        assert D('.00922876')<p0<D('.00922878')
        cap=a(p0)/2
        assert D('.01658627')<cap<D('.01658628')
        results=[]
        for mu in (D(0),D('.001'),D('.005'),D('.010'),D('.015'),cap,D('.020')):
            pstar=p0 if mu>=cap else inv(8*mu)/2 if mu else D(0)
            val=exponent(pstar,mu)
            # Minimize the original continuous expression directly, without the derivative.
            left,right=D(0),delta
            for _ in range(151):
                step=(right-left)/3
                if exponent(left+step,mu)<exponent(right-step,mu): right-=step
                else: left+=step
            direct=exponent((left+right)/2,mu)
            assert abs(direct-val)<D('1e-24') and abs((left+right)/2-pstar)<D('1e-18')
            assert val>=a(pstar)
            results.append({k:str(v) for k,v in dict(mu=mu,p=pstar,a=a(pstar),E=val,G=val-a(pstar),direct_E=direct).items()})
        return results


def small_four():
    # Four lists of size 2, with two-bit vertex labels. Include maximally unbalanced buckets.
    done=all_matches=reread=0
    vertices=list(product(range(2),repeat=4))
    pairs=list(product(range(2),repeat=2))
    for lab in product(range(4),repeat=8):
        keys=[{(i,j):lab[f+i]^lab[f+2+j] for i,j in pairs} for f in (0,4)]
        oracle={v for v in vertices if keys[0][v[:2]]==keys[1][v[2:]]}
        seen=[]
        for z in range(2):
            L,R=([pair for pair in pairs if row[pair]//2==z] for row in keys)
            reread+=int(len(L)>2)
            for idx in range(0,len(L),2):
                chunk=L[idx:idx+2]
                for pair in R:
                    for old in chunk:
                        if (keys[0][old]&1)==(keys[1][pair]&1):
                            seen.append(old+pair)
        assert set(seen)==oracle and len(seen)==len(oracle)
        all_matches+=len(oracle)
        done+=1
    assert all_matches==done*4
    return dict(labelings=done,matching_tuples=all_matches,reread_groups=reread)


if __name__=='__main__':
    result=dict(rows=compute(),chunk_test=small_four(),
        single_list_for_n4096_weight9=comb(512,9),
        four_lists_bytes_at_one_bit_per_vertex=4*comb(512,9)//8)
    print(json.dumps(result,indent=2))
