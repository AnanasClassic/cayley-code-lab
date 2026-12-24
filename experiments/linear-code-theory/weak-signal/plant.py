"""Small self-contained generator and checks. For research on random binary codes."""
from math import comb
from random import Random
from itertools import combinations, product
from fractions import Fraction as F
from collections import Counter
from formulas import j0,require,geom

def bits(z):
    while z:
        b=z&-z
        yield b.bit_length()-1
        z^=b

def eliminate(rows,n):
    """RREF over F2 with independent coordinate order."""
    a=list(rows)
    piv=[]
    for i in range(n):
        t=len(piv)
        j=next((l for l in range(t,len(a)) if (a[l]>>i)&1),None)
        if j is None:continue
        a[t],a[j]=a[j],a[t]
        for l in range(len(a)):
            if l!=t and (a[l]>>i)&1:a[l]^=a[t]
        piv.append(i)
        if len(piv)==len(a):break
    return a,piv

def random_matrix(n,rng,w=None):
    """Returns rows (as integers) and optional separate label x. Hold out the label."""
    if n%2 or n<4 or w is not None and not 1<=w<=n:raise ValueError("parameters")
    x=None
    if w is not None:
        x=sum(1<<i for i in rng.sample(range(n),w))
        b=x&-x
    r=n//2
    while True:
        rows=[rng.getrandbits(n) for _ in range(r)]
        if w is not None:
            rows=[row^(b if (row&x).bit_count()&1 else 0) for row in rows]
        if len(eliminate(rows,n)[1])==r:break
    if w is not None:
        require(x.bit_count()==w and all((row&x).bit_count()%2==0 for row in rows))
    return rows,x

def small_spectrum(rows,n):
    if n>30:raise ValueError("only for small checks")
    mat,p=eliminate(rows,n)
    basis=[(1<<i)+sum(1<<j for h,j in zip(mat,p) if h>>i&1) for i in range(n) if i not in p]
    x=0;cnt=Counter();mins=[];d=n+1
    for i in range(1,1<<len(basis)):
        x^=basis[(i&-i).bit_length()-1]
        w=x.bit_count();cnt[w]+=1
        if w<d:d=w;mins=[]
        if w==d:mins.append(x)
    return d,cnt,mins

def tiny_distribution():
    # Count the exact regular and planted laws on all full-rank 2 x 4 matrices.
    n=4;w=2
    H=[a for a in product(range(16),repeat=2) if len(eliminate(a,4)[1])==2]
    X=[x for x in range(16) if x.bit_count()==w]
    target=Counter()
    for x in X:
        sub=[a for a in H if all((h&x).bit_count()%2==0 for h in a)]
        for a in sub:target[a]+=F(1,len(X)*len(sub))
    lam=F(comb(n,w)*(2**(n//2)-1),2**n-1)
    for a in H:
        d,ct,_=small_spectrum(a,n)
        require(target[a]==F(ct[w],len(H))/lam)
    print('size-bias identity matrices',len(H),'lambda',lam)

def pilot():
    print('n w trials planted_is_min unique_min natural_min_eq_w')
    for n in (16,24,28):
        for w in (j0(n)-1,j0(n)):
            plant_rng=Random(162017+n*1000+w)
            plain_rng=Random(162018+n*1000+w)
            a=b=c=0
            for trial in range(128):
                rows,x=random_matrix(n,plant_rng,w)
                d,ct,mins=small_spectrum(rows,n)
                require(d<=w and ct[w]>0)
                a+=int(d==w);b+=int(mins==[x])
                rows,x2=random_matrix(n,plain_rng)
                c+=int(small_spectrum(rows,n)[0]==w)
            print(n,w,128,a,b,c)

def rank_geometry():
    # Explicitly count successful sets for each m in two small codes.
    rng=Random(6162);n=12;r=n//2
    for trial in range(2):
        rows,_=random_matrix(n,rng)
        d,ct,X=small_spectrum(rows,n)
        x=X[0]
        allB=[sum(1<<i for i in bs) for bs in combinations(range(n),r)]
        ac=rng.choice(allB)
        t=(x&ac).bit_count()
        counts=Counter();pre=Counter();post=Counter()
        for B in allB:
            m=(B&ac).bit_count();counts[m]+=1
            if (x&~B).bit_count()!=1:continue
            pre[m]+=1
            if len(eliminate([h&B for h in rows],n)[1])==r:
                post[m]+=1
                missing=x&~B
                rhs=sum((((h&missing).bit_count()&1)<<i) for i,h in enumerate(rows))
                # Solve directly by enumerating the residual choices on a six-bit block.
                solutions=[]
                z=B
                while True:
                    val=sum((((h&z).bit_count()&1)<<i) for i,h in enumerate(rows))
                    if val==rhs:solutions.append(z|missing)
                    if not z:break
                    z=(z-1)&B
                require(solutions==[x])
        for m in counts:require(F(pre[m],counts[m])==geom(n,d,t,m,1))
        print('n=12 d',d,'t',t,'sets',len(allB),'pre/post rank',sum(pre.values()),sum(post.values()))

if __name__=='__main__':
    tiny_distribution()
    rank_geometry()
    pilot()
