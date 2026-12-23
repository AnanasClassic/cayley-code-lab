"""Rational enclosures for the support constraint in partial.pdf."""
from flatcert import I,Q,log
from ordercert import certified,middle,idem
import math,csv,sys
def entropy(f,lg):return -f*lg(f)-(1-f)*lg(1-f)
def law(p,z,lg,positive):
    m=1<<(p-2)
    shift=2 if positive else 0
    C=[(2,1),(m,m-1),(m+1,2*m),(m+2,m-1)]
    if not positive:C=[(0,1)]+C
    u=[c*z**(w-shift)for w,c in C];Z=sum(u)
    d=sum(h*w for (w,c),h in zip(C,u))/Z
    return lg(Z)-(d-shift)*lg(z),d,1-1/Z
def bound(p):
    m=1<<(p-2);f=Q(1,p);h=entropy(I(f),log)
    # H(X|X!=0) <= 1 + P(y!=0|X!=0) log2(2^p - 2).
    low=m*(1-h-f)/p
    assert low.lo>1
    r={}
    for positive in (False,True):
        def eq(z,lg):
            H=law(p,z,lg,positive)[0]
            if positive:return entropy(f,lg)+f*H-1
            return H-1
        z=middle(.001,1,lambda v:eq(v,math.log2))
        t=certified(z,lambda x:eq(x,log))
        idem(eq(t,log),8)
        H,D,q=law(p,t,log,positive)
        if positive:r['cap']=D*f
        else:r.update(q=q,d=D)
    r.update(lower=low,whole=I(Q(2*m+1,2*p)))
    assert r['q'].lo>f and r['d'].hi<1 and r['cap'].lo>low.hi and r['cap'].hi<r['whole'].lo
    out=dict(p=p,n=2*m+1)
    for k,v in r.items():
        a,b=v.bracket(7);out[k+'_lo']=a;out[k+'_hi']=b
        assert v.hi-v.lo<Q(1,10**7)
    return out
if __name__=="__main__":
    rows=[bound(p)for p in (7,8,9,10)]
    for v in rows:print(*v.values())
    if len(sys.argv)>1:
        with open(sys.argv[1],'w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
