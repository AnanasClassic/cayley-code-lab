"""Independent finite checks for the two mathematical models, Python 3.10+."""
from itertools import combinations, product
from math import comb, log2, prod, exp
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter

def require(ok):
    if not ok: raise ValueError("failed check")
def h(x):
    return -x*log2(x)-(1-x)*log2(1-x)
l,r=0.0,.5
for _ in range(70):
    m=(l+r)/2
    if h(m)<.5: l=m
    else:r=m
d=(l+r)/2
print("delta=%.12f E=%.12f kappa=%.12f" % (d,.5*(1-h(2*d)),prod(1-2**-j for j in range(1,70))))
def binom(n,k):
    return comb(n,k) if 0<=k<=n else 0
def hg(N,D,L,t):
    return F(binom(D,t)*binom(N-D,L-t),comb(N,L))
def geom(n,a,b,t,m,s):
    return sum(hg(a,t,m,t-i)*hg(n-a,b-t,n//2-m,b-t-s+i) for i in range(s+1) if i<=t)
def plain(n,b,s):return hg(n,b,n//2,b-s)
def scale(n):
    j=0
    while comb(n,j)<2**(n//2):j+=1
    return j
print("Geometry before rank test. n d a t m log2(P_unif) P_tilt/P_unif")
for n in (256,512,1024,2048,4096,8192):
    b=scale(n);a=b+1;t=(a*b+n//2)//n;m=(3*a+2)//4;s=4
    u=plain(n,b,s);v=geom(n,a,b,t,m,s)
    require(u==F(comb(n//2,s)*comb(n//2,b-s),comb(n,b)))
    if n<=1024: require(u==sum(hg(n,b,a,i)*geom(n,a,b,i,m,s) for i in range(b+1)))
    print(n,b,a,t,m,round(log2(u),4),"%.8g"%float(v/u))
# Check geometry independently by explicit coordinate sets.
count=0
for n in (6,8,10):
    for a in range(2,n//2+1):
        Z=set(range(a))
        for b in range(1,a):
            for t in range(b+1):
                X=set(range(t))|set(range(a,a+b-t))
                samples=Counter();hits=Counter()
                for B in combinations(range(n),n//2):
                    m=len(Z.intersection(B)); samples[m]+=1
                    if len(X.difference(B))==1:hits[m]+=1
                for m in samples:
                    require(F(hits[m],samples[m])==geom(n,a,b,t,m,1));count+=1
print("explicit geometric identities:",count)

# Exact finite record chain, no random seeds or fitting. All [6,3] binary codes.
def span(rows):
    S={0}
    for v in rows:
        S|={x^v for x in S}
    return tuple(sorted(S))
codes={span(rows) for rows in combinations(range(1,64),3)}
codes=sorted(C for C in codes if len(C)==8)
require(len(codes)==1395)
sets=[sum(1<<i for i in sub) for sub in combinations(range(6),3)]
def finite(C):
    wt=int.bit_count
    best=min(map(wt,C[1:]))
    def lookup(B):
        if any(not x&~B for x in C[1:]): return 0
        return min((x for x in C if wt(x&~B)==1),key=lambda x:(wt(x),x))
    tab={B:lookup(B) for B in sets}
    hits=sum(x!=0 and wt(x)==best for x in tab.values())
    require(hits>0)
    @lru_cache(None)
    def time(z):
        if z and wt(z)==best: return F(0)
        m=(3*wt(z)+2)//4
        tilt=[B for B in sets if wt(B&z)==m] if z and wt(z)<=3 else sets
        q=F(1,2)
        cost=F(1);pr=F(0)
        for B,x in tab.items():
            if not x or z and wt(x)>=wt(z): continue
            p=q/len(sets)+(1-q)*(B in tilt)/len(tilt)
            pr+=p;cost+=p*time(x)
        return cost/pr
    return time(0)*F(hits,len(sets))
ratios=[finite(C) for C in codes]
require(max(ratios)<=2 and min(ratios)>0)
print("all [6,3] codes, s=1, q=1/2, tilt if 1<=a<=3, exact E[T]/E[T0]")
print("faster, same, slower",sum(x<1 for x in ratios),ratios.count(1),sum(x>1 for x in ratios))
print("min/mean/max",min(ratios),float(sum(ratios)/len(ratios)),max(ratios))

# Pairing law, exact marginal and domination with a linear link.
def matching(xs):
    if not xs:
        yield []
    else:
        for j in range(1,len(xs)):
            for tail in matching(xs[1:j]+xs[j+1:]):
                yield [(xs[0],xs[j])]+tail
def pairtest(n):
    score=[F(i,n-1) for i in range(n)]
    b=F(1,4)
    law=Counter()
    pairs=list(matching(list(range(n))))
    for row in pairs:
        for bits in product([0,1],repeat=n//2):
            chosen=frozenset(p[v] for p,v in zip(row,bits))
            law[chosen]+=prod(F(1,2)+b*(score[p[v]]-score[p[1-v]]) for p,v in zip(row,bits))/len(pairs)
    require(sum(law.values())==1)
    avg=sum(score)/n
    for i in range(n):
        require(sum(p for S,p in law.items() if i in S)==F(1,2)+b*n*(score[i]-avg)/(n-1))
    require(float(max(law.values())*len(law))<=exp(2*float(b*sum(abs(v-avg) for v in score))))
    print("pair law n=%d perfect matchings=%d subsets=%d density_max=%.7f"%(n,len(pairs),len(law),float(max(law.values())*len(law))))
for n in (4,6,8):pairtest(n)

G=((1-d)/(1-2*d))**.5
print("G=%.10f G_mix=%.10f"%(G,(1+G)/2))
print("Exact middle m. n d a m argmax_t max_geom_ratio")
for n in (256,512,1024,2048,4096):
    b=scale(n);a=b+1;m=(a+1)//2;s=4
    u=plain(n,b,s)
    ratios=[geom(n,a,b,t,m,s)/u for t in range(b+1)]
    # Independent conditional-counting formula for the very same probability ratio.
    for t,z in enumerate(ratios):
        alt=sum(hg(b,t,s,i)*hg(n-b,a-t,n//2-b+s,m-t+i) for i in range(s+1))
        require(z*hg(n,a,n//2,m)==alt)
    print(n,b,a,m,ratios.index(max(ratios)),"%.9f"%float(max(ratios)))

# Plant x={0,1} and z={1,2,3} in the kernel of a 3 x 6 matrix.
# Fix S={0}, so B contains 1, and D=2. Two choices of the last column.
# B,B' share columns 1,2. Column 3 is free to solve the second constraint.
nmat=single=both=0
for c1,c2,c4,c5 in product(range(8), repeat=4):
    H=(c1,c1,c2,c1^c2,c4,c5)
    require(H[0]^H[1]==0 and H[1]^H[2]^H[3]==0)
    e1=(len(span((H[1],H[2],H[4])))==8)
    e2=(len(span((H[1],H[2],H[5])))==8)
    nmat+=1;single+=e1;both+=e1 and e2
kap3=prod(1-F(1,1<<i) for i in range(1,4))
require(F(single,nmat)==kap3 and F(both,nmat)==kap3*F(1,2))
print("two planted words, matrices=%d single=%s joint=%s"%(nmat,F(single,nmat),F(both,nmat)))
