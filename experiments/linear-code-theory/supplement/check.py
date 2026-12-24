"""Tiny exact checks for the supplement. Standard Python 3.10+, no inputs required."""
import csv
import math
from itertools import combinations, product
from statistics import mean
from pathlib import Path
from sys import argv
from fractions import Fraction as F

def require(condition):
    if not condition:
        raise ValueError("check failed")

def h(x):
    return 0 if x in (0, 1) else -x*math.log2(x)-(1-x)*math.log2(1-x)
def hp(x): return math.log2((1-x)/x)
def inv(y):
    a,b=0.,.5
    for _ in range(66):
        c=(a+b)/2
        if h(c)<y: a=c
        else: b=c
    return (a+b)/2
d=inv(.5)
def parameters(s,expanded):
    m=.5+s*expanded
    u=inv(2*s/m)
    p=m*u
    q=(d-p)/(.5-s)
    df=-1-math.log2(1-q)+hp(q)*(2+expanded*math.log2(1-u))/hp(u)
    return df,p,(.5-s)*(1-h(q))
def optimum(expanded):
    a,b=1e-10,.12
    require(parameters(a,expanded)[0]<0<parameters(b,expanded)[0])
    for _ in range(64):
        c=(a+b)/2
        if parameters(c,expanded)[0]<0: a=c
        else: b=c
    return (a+b)/2
def direct_minimum(expanded):
    a,b=0.,.12
    for _ in range(70):
        x=(2*a+b)/3
        y=(a+2*b)/3
        if parameters(x,expanded)[2]<parameters(y,expanded)[2]: b=y
        else: a=x
    return (a+b)/2

e0=.5*(1-h(d/.5))
print(f"delta={d:.12f} E0={e0:.12f}")
s0,s1=map(optimum,[0,1])
for i,s in [(0,s0),(1,s0),(1,s1)]:
    df,p,e=parameters(s,i)
    eps=1e-6
    fd=(parameters(s+eps,i)[2]-parameters(s-eps,i)[2])/(2*eps)
    require(abs(fd-df)<1e-7)
    print(f"expanded={i} s={s:.12f} mu={s/2:.12f} p={p:.12f} E={e:.12f} derivative={df:+.4g}")
require(parameters(s1,1)[2]<parameters(s0,1)[2]<parameters(s0,0)[2]<e0)
for i,s in enumerate([s0,s1]):
    z=direct_minimum(i)
    require(abs(s-z)<1e-7 and abs(parameters(s,i)[2]-parameters(z,i)[2])<1e-12)
    print("direct minimum expanded=%d: s=%.9f" % (i,z))
for j in range(1,121):
    s=j/1000
    for z in range(j,251,5):
        b=z/1000
        m=.5+b
        p=m*inv(2*s/m)
        if p<=d:
            g=.5-s-(.5-b)*h(min(.5,(d-p)/(.5-b)))
            require(g>=parameters(s,1)[2]-1e-12)

def dot(x,y): return (x&y).bit_count()&1
def kernel(H,n): return [x for x in range(1<<n) if all(not dot(y,x) for y in H)]
def restrict(x,I): return sum(((x>>j)&1)<<i for i,j in enumerate(I))
def span_add(D,y): return D|{x^y for x in D}

# A small Adaptive policy. The next information set depends on the exact previous answer.
def ask(D,hist):
    if not hist: return (0,1),1
    if len(hist)==1: return ((0,2) if hist[0]&4 else (1,3)),2
    return (0,1),1  # repeat a dependent query
def initial_hit(D,w): return any(y and y.bit_count()<=w for y in D)
def direct(C,n,w):
    D={0};hist=[]
    for _ in range(3):
        I,u=ask(D,hist)
        if len({restrict(y,I) for y in C})!=len(C): return 0
        y=next(y for y in C if restrict(y,I)==u)
        hist.append(y);D=span_add(D,y)
        if initial_hit(D,w): return 1
    return 0
def mass(n,r,w,D,hist):
    if initial_hit(D,w): return F(1),F(1)
    if len(hist)==3: return F(0),F(1)
    I,u=ask(D,hist);P={restrict(x,I):x for x in D}
    if len(P)<len(D): return F(0),F(0)
    if u in P: return mass(n,r,w,D,hist+[P[u]])
    a,b=F(0),F(0)
    for y in range(1<<n):
        if restrict(y,I)!=u: continue
        i,j=mass(n,r,w,span_add(D,y),hist+[y])
        a+=i;b+=j
    return a/(1<<r),b/(1<<r)
n,r,w=4,2,1
num=sum(direct(kernel(H,n),n,w) for H in product(range(1<<n),repeat=r))
ma,total=mass(n,r,w,{0},[])
require(F(num,1<<(n*r))<=ma<=total<=1)
print(f"adaptive, 256 matrices: true first hit={num}/256 <= dropped-rank mass={ma}, total mass={total}")
# A minimum can enter the span without appearing as the newest answer.
require(not initial_hit({0,7},1) and (15).bit_count()>1 and initial_hit(span_add({0,7},15),1))

# Verify the high/low alternatives for strict descents on every 4 x 3 systematic block.
def independent(seq):
    D={0}
    for x in seq:
        require(x not in D)
        D=span_add(D,x)
def descents():
    k,r=3,4
    count=0
    for A in product(range(1<<r),repeat=k):
        f=[0]*(1<<k)
        for i in range(1,len(f)):
            f[i]=f[i&(i-1)]^A[(i&-i).bit_length()-1]
        v=[i.bit_count()+f[i].bit_count() for i in range(len(f))]
        stack=[[1],[2],[4]]
        while stack:
            path=stack.pop();x=path[-1]
            if x.bit_count()==3:
                count+=1
                j=next(i for i,y in enumerate(path) if y.bit_count()==2)
                if v[path[j]]>=r//2+2:
                    require(f[path[0]].bit_count()>=r//2+1)
                else:
                    require(f[x].bit_count()<=r//2-1)
                independent([path[0],path[j],x])
            else:
                for t in range(k):
                    y=x^(1<<t)
                    if y and v[y]<v[x]: stack.append(path+[y])
    require(count>0)
    print(f"strict descents, 4096 systematic blocks, paths from 1 to 3 info bits={count}")
descents()

# Every sequence of four different first changes gives rank >= 3, including repeated flips.
seqcount=0
for path in product(range(4),repeat=5):
    if len(set(path))!=4: continue
    for start in range(16):
        x=start
        seen=set()
        points=[]
        D={0}
        for bit in path:
            x^=1<<bit
            if bit in seen: continue
            seen.add(bit)
            points.append(x)
            D=span_add(D,x)
        independent([v^start for v in points])
        require(len(D)>=8)
        seqcount+=1
print("first-change rank checks:",seqcount)

# Quotient condition for expanded lists. Check 3 x 6 matrices with a full-rank, ordered-by-value residual
# pair of columns. Part sizes 1,1,1,1 and all 15 nonzero patterns are allowed.
def quotient():
    n=6;r=3;valid=hits=0
    for c1,c2 in combinations(range(1,8),2):
        tails={0:0,c1:1,c2:2,c1^c2:3}
        z,= [z for z in range(1,8) if not dot(c1,z) and not dot(c2,z)]
        for cols in product(range(8),repeat=4):
            labels=tuple(dot(c,z) for c in cols)
            for u in range(1,16):
                valid+=1
                syndrome=label=0
                for i,x in enumerate(cols):
                    if u>>i&1: syndrome^=x;label^=labels[i]
                require((label==0)==(syndrome in tails))
                if label==0:
                    t=tails[syndrome]
                    require(syndrome==((c1 if t&1 else 0)^(c2 if t&2 else 0)))
                    hits+=1
    require(2*hits==valid)
    print(f"expanded quotient, distinct nonzero residual columns up to order: {hits}/{valid}")
quotient()
if len(argv)>1:
    rows=list(csv.DictReader(Path(argv[1]).open(encoding="utf-8")))
    require(len(rows)==120)
    for dset in [rows,[r for r in rows if int(r["n"])==4080],[r for r in rows if int(r["n"])==4080 and int(r["k"])==2040]]:
        gaps=[int(r["Sisyphus_5s"])-int(r["Linear_5s"]) for r in dset]
        print("pairs",len(dset),"win/tie/loss",[sum((x>0)-(x<0)==j for x in gaps) for j in (1,0,-1)])
        for alg in ["Linear","Sisyphus"]:
            print(alg, "weight, %, capped time", *(round(mean(xs),6) for xs in
            [[int(r[alg+"_5s"]) for r in dset],[100*int(r[alg+"_5s"])/int(r["n"]) for r in dset],
             [float(r[alg+"_seconds_capped"]) for r in dset]]))
