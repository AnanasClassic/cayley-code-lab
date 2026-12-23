"""Small deterministic examples. No external files or training. Python >=3.10."""
from fractions import Fraction as F
from math import comb, prod, log2, exp, log
from itertools import product, combinations
from collections import Counter

def require(x):
    if not x: raise ArithmeticError("failed check")

def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]
def mul(a,b):
    t=list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in t] for row in a]
def inverse(a):
    n=len(a); b=[list(map(F,row+unit)) for row,unit in zip(a,eye(n))]
    for i in range(n):
        j=next((j for j in range(i,n) if b[j][i]),None)
        if j is None: return
        b[i],b[j]=b[j],b[i]
        b[i]=[v/b[i][i] for v in b[i]]
        for j in range(n):
            if i!=j: b[j]=[t-b[j][i]*s for t,s in zip(b[j],b[i])]
    return [row[n:] for row in b]

def wt(cols,u):return u.bit_count()+sum((v&u).bit_count()%2 for v in cols)
def labels(cols,k):
    return {u:wt(cols,u) for u in range(1,1<<k) if u.bit_count()<=3}
def recover(k,table):
    """Only sizes and weights of sums of up to three rows are visible."""
    bits=[1<<i for i in range(k)]
    def p(x): return table[x]-x.bit_count()
    def g(x,y): return p(x) if x==y else F(p(x)+p(y)-p(x|y),2)
    def triple(x,y,z):
        if z in (x,y): return g(x,y)
        if x==y: return g(x,z)
        return F(p(x|y|z)-p(x)-p(y)-p(z)+2*(g(x,y)+g(x,z)+g(y,z)),4)
    gram=[[g(x,y) for y in bits] for x in bits]
    inv=inverse(gram)
    if inv is None: return
    projectors={0:eye(k)}
    for z in bits:
        Q=mul([[triple(x,y,z) for y in bits] for x in bits],inv)
        nxt={}
        for u,P in projectors.items():
            R=mul(Q,P)
            S=[[a-b for a,b in zip(r,s)] for r,s in zip(P,R)]
            for value,L in ((u|z,R),(u,S)):
                if any(any(row) for row in L): nxt[value]=L
        projectors=nxt
        require(len(projectors)<=k)
    return sorted(projectors)
for k in (2,3):
    ns=0
    for cols in product(range(1<<k),repeat=k):
        A=[[x>>i&1 for x in cols] for i in range(k)]
        a=recover(k,labels(cols,k))
        require((a is None)==(inverse(A) is None))
        if a is not None:
            ns+=1;require(sorted(cols)==a)
    print(f"k={k}: all {2**(k*k)} matrices, real full rank={ns}, exact recovery={ns}")
examples=("0110110","1001110")
tail=["0101101","0011011","1111000","1111110","1111101","1111011"]
tables=[]
for row in examples:
    rows=[row]+tail
    cols=[sum((int(rows[i][j])<<i) for i in range(7)) for j in range(7)]
    tb=labels(cols,7); tables.append(tb)
    pred=recover(7,tb)
    require(pred==sorted(cols))
    dist=Counter(wt(cols,u) for u in range(1,128))
    require(all(wt(cols,u)==wt(pred,u) for u in range(1,128)))
    print("A first row",row,"d",min(dist),"wt(123)",tb[7],"spectrum",sorted(dist.items()))
require(all(tables[0][u]==tables[1][u] for u in tables[0] if u.bit_count()<=2))
require([tables[i][7] for i in (0,1)]==[3,7])
print("differences among triples:",[u for u in tables[0] if tables[0][u]!=tables[1][u]])

def h(x):return -x*log2(x)-(1-x)*log2(1-x)
lo,hi=0.,.5
for _ in range(64):
    a=(lo+hi)/2
    if h(a)<.5:lo=a
    else:hi=a
d=(lo+hi)/2
E=.5*(1-h(2*d));rho=1-log2(1+2**-.5)
print("delta=%.12f E0=%.12f R=%.12f"%(d,E,rho))
for c in (8,16,24,32):
    print("p=%d/n residual gain<=%.9f"%(c,.5*log2(1+exp(-2*c*d))))
print("critical c at gain 0.001", -log(2**(.002)-1)/(2*d))
# Compare exact Fourier identity with explicit enumeration, H has 2 rows of length 4.
x=7
mat=list(product(range(16),repeat=2))
def dot(a,b): return (a&b).bit_count()%2
def parity(H):return all(not dot(row,x) for row in H)
def utility(H):return F(1+sum(dot(v,3) for v in H)+4*int(parity(H)),7)
def chi(H,y):return (-1)**sum(dot(v,x) for i,v in enumerate(H) if y>>i&1)
for p in (F(0),F(1,8),F(1,2)):
    coeff=[sum(utility(H)*chi(H,t) for H in mat)/len(mat) for t in range(4)]
    fourier=sum(v*(1-2*p)**(t.bit_count()*x.bit_count()) for t,v in enumerate(coeff))
    actual=F(0)
    for H in mat:
        if not parity(H):continue
        for N in mat:
            j=sum(t.bit_count() for t in N)
            actual+=utility(tuple(a^b for a,b in zip(H,N)))*p**j*(1-p)**(8-j)/64
    require(fourier==actual)
    require(actual<=coeff[0]*(1+(1-2*p)**x.bit_count())**2)
    print("p",p,"exact conditional expectation",actual)

# Pair counting: a row-space constraint D is encoded by the span of the observed words.
# Work before conditioning the entire H on rank. Each H has two 4-bit rows.
sets=[i for i in range(16) if i.bit_count()==2]
def solve(H,B,u):
    ys=[y for y in range(16) if y&~B==u and all(not dot(h,y) for h in H)]
    if len(ys)==1:return ys[0]
def span(xs):
    S={0}
    for x in xs:S.update({v^x for v in S})
    return S
def kap(m):return prod((1-F(1,2**i) for i in range(1,m+1)),start=F(1))
def projrank(S,B):
    return len({x&~B for x in S})==len(S)
def allvec(B,u):return [y for y in range(16) if y&~B==u]
def pivot(B,t):return [1<<j for j in range(4) if not(B>>j&1)][t]
def kernels(B,t):
    return [solve(H,B,pivot(B,t)) for H in mat]
cache={(B,t):kernels(B,t) for B in sets for t in range(2)}
tests=Counter()
for B,D in product(sets,repeat=2):
    for i,j in product((0,1),repeat=2):
        table=Counter(zip(cache[B,i],cache[D,j]))
        for u,v in product(allvec(B,pivot(B,i)),allvec(D,pivot(D,j))):
            U=span([u,v])
            ok=projrank(U,B) and projrank(U,D)
            if ok:
                im=span([1<<l for l in range(4) if (B|D)>>l&1]+[u,v])
                rankdiff=(len(im)//len(U)).bit_length()-1-2
                val=F(1,len(U)**2)*kap(2)*kap(rankdiff)
            else:val=0
            require(F(table[u,v],256)==val)
            tests["impossible" if not ok else "shared" if u==v else "independent"]+=1
print("all pair rank checks",dict(tests))

# Scalar observations on one fixed H. Rule for reporting changes with the preceding message.
def msg(B,y,t):
    return int(y is not None and (y.bit_count()<=2 if t==0 else (y&5).bit_count()==1))
def mean(xs):return sum(xs)/len(xs)
law={};ideal={}
for t in (0,1):
    law[t]=[F(sum(msg(B,cache[B,t][j],t) for B in sets),len(sets)) for j in range(len(mat))]
    ideal[t]=kap(2)*mean([F(msg(B,y,t)) for B in sets for y in allvec(B,pivot(B,t))])
    require(mean(law[t])==ideal[t])
def pattern(bits,prob):
    last=0; z=F(1)
    for b in bits:
        p=prob(last)
        z*=p if b else 1-p
        last=b
    return z
tv=F(0)
for bits in product((0,1),repeat=3):
    q=pattern(bits,lambda t:ideal[t])
    for j in range(len(mat)):
        p=pattern(bits,lambda t:law[t][j])
        ratio=F(1);last=0
        for b in bits:
            s=ideal[last]; r=law[last][j]
            ratio*=r/s if b else (1-r)/(1-s)
            last=b
        require(p==q*ratio)
        tv+=abs(p-q)
print("3 adaptive messages, all 256 matrices: TV(H,messages) =",tv/(2*len(mat)))
# Rank probes on public blocks reconstruct the entire systematic block.
rank_checks=0
for B in sets:
    for t in (0,1):
        for i,y in enumerate(cache[B,t]):
            if y is None:continue
            pred=pivot(B,t)
            for c in range(4):
                if B>>c&1:
                    C=(B^(1<<c))|pivot(B,t)
                    if cache[C,0][i] is not None:pred|=1<<c
            require(y==pred);rank_checks+=1
print("row reconstruction via rank bits",rank_checks)

# Erasure experiment on all 2 x 4 matrices. Erasing a nonpivot in a planted
# support must leave greedy pivots unchanged. A one-feature final layer allows
# the three rankings a=-1,0,1 with index tie breaking.
def cols_of(H):return [sum(((h>>j)&1)<<i for i,h in enumerate(H)) for j in range(4)]
def pivots(cols,skip):
    piv=0; sp={0}
    for j,v in enumerate(cols):
        if j==skip or v in sp: continue
        piv|=1<<j;sp.update({w^v for w in sp})
    return piv
def choose(cols,a):
    return sum(1<<j for j in sorted(range(4),key=lambda j:(-a*cols[j].bit_count(),j))[:2])
def inner_cover(rem,i):
    S=set()
    for a in (-1,0,1):
        ranked=sorted([j for j in range(4) if j!=i],key=lambda j:(-a*rem[j].bit_count(),j))
        S.add((1<<ranked[0])|(1<<ranked[1]))
        S.add((1<<ranked[0])|(1<<i))
    return S
checked=0; views=0
for v in range(1,16):
    for i in range(4):
        if not(v>>i&1):continue
        seen=set()
        for H in mat:
            if any(dot(hh,v) for hh in H):continue
            cols=cols_of(H)
            seen.add(tuple(cols[:i]+cols[i+1:]))
            P=pivots(cols,-1)
            if not (P>>i&1):require(P==pivots(cols,i))
            require(v&~P)
            cover=inner_cover(cols,i)
            for a in (-1,0,1):
                require(choose(cols,a) in cover)
                checked+=1
        require(len(seen)==64);views+=1
print("punctured laws",views,"each covers 64/64 remaining matrices; ranking checks",checked)
# Pairwise independent cells of the affine advice array, two bits of input and output.
for i,j in combinations(range(4),2):
    hist=Counter()
    for a,b,c in product(range(4),repeat=3):
        def draw(idx):return (dot(a,idx)+2*dot(b,idx))^c
        hist[draw(i),draw(j)]+=1
    require(len(hist)==16 and set(hist.values())=={4})
print("affine advice seeds=64, all six cell pairs independent")
for k in range(1,21):
    for t in range(k+1):
        value=t+2*sum((-1)**ell*max(t-ell,0) for ell in range(1,k))
        require(value==t%2)
print("ReLU parity identity k=1..20 checked")
