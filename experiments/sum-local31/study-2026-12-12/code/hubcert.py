"""Exact weight enumerators and outward-rounded bounds for partial.pdf."""
from flatcert import I,Q,log
import sys,csv,math,itertools
from collections import Counter
cases=[
    (32,7,24,656),(48,8,31,669),(64,10,43,708),
    (128,13,62,715),(256,19,81,748),(640,28,124,812),
    (1024,38,135,842),(2048,53,231,880),(3200,68,279,900)]
simplex=[(7,20,803),(8,30,865),(9,39,913),(10,40,952)]
def sizes(p,t,g):
    assert 2<=t<p-1 and 1<=g<p-t<=g*t
    m,r=divmod(p-t,g)
    a=[m+1]*r+[m]*(g-r)+[t]
    assert a[0]>=2 and sum(a)==p and min(a)>=1 and max(a)==t
    return a
def extra(a):
    s=0
    for m in a:
        v=(((1<<m)-1)<<s)^(s!=0)
        yield v
        s+=m
def F(a,z):
    b=list(a);b[0]-=1
    counts=Counter(b)
    def parity(m,v):return ((1+z)**(m+1)+(-1)**v*(1-z)**(m+1))/2
    return sum(z**v*math.prod(parity(m,v)**k for m,k in counts.items())for v in [0,1])
def lower(t,q,Fp,z):
    assert 0<z<1 and 0<q<1 and q*(1+Fp)<Fp
    h=-q*log(q)-(1-q)*log(1-q)
    return (t-h-q*log(Fp))/(-log(z))
def check():
    count=0;subsets=0
    for p in range(4,11):
        for t in range(2,p-1):
            for g in range(1,p-t):
                if g*t<p-t:continue
                a=sizes(p,t,g);cols=[1<<i for i in range(p)]+list(extra(a))
                z=Q(3,5)
                W=[sum((x&c).bit_count()%2 for c in cols)for x in range(1<<p)]
                assert sum(z**w for w in W)==F(a,z)
                assert min(W[1:])>=2
                assert sum(W[x<<(p-t)]for x in range(1<<t))==(t+1)*(1<<(t-1))
                count+=len(W)
                for S in range(1<<p):
                    # Ranks of the check restrictions belonging to all touched groups.
                    idx=0;rows=[]
                    for m,c in zip(a,cols[p:]):
                        if S&(((1<<m)-1)<<idx):rows.append(c&S)
                        idx+=m
                    assert len(rows)*t>=S.bit_count()
                    assert len({x.bit_length()for x in rows})==len(rows)and 0 not in rows
                    subsets+=1
    print(count,'messages;',subsets,'coordinate supports checked on small cases')
def certificates():
    for p,t,g,m in cases:
        a=sizes(p,t,g);N=p+g+1
        z=Q(m,1000);q=Q(t,p)
        C=list(extra(a))
        assert len(set(C))==g+1 and min(x.bit_count()for x in C)>=2
        assert len({x.bit_length()for x in C})==len(C)
        assert F(a,Q(1))==1<<p and F(a,Q(0))==1
        Fp=F(a,z)-1
        v=lower(t,q,Fp,z)
        assert v.lo>Q(t+1,2)
        yield 'hub',p,t,N,g,q,z,v
    for p,qnum,mil in simplex:
        m=1<<(p-2);q=Q(qnum,100);z=Q(mil,1000)
        Fp=z*z+z**m*((m-1)+2*m*z+(m-1)*z*z)
        v=lower(1,q,Fp,z);assert v.lo>1 and q>Q(1,p)
        yield 'simplex',p,1,2*m+1,0,q,z,v
def run(path=None):
    rows=[]
    check()
    for family,p,t,N,g,q,z,v in certificates():
        lo,hi=v.bracket(6)
        assert v.hi-v.lo<Q(1,10**9)
        row=dict(family=family,p=p,t=t,N=N,g=g,z=z,q=q,alpha=q-Q(t,p),rate=Q(p-t,N),
                 split=Q(t+1,2),lo=lo,hi=hi,whole=Q(t*N,2*p))
        rows.append(row)
        print(*row.values())
    if path:
        with open(path,'w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

