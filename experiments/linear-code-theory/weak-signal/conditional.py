"""Conditional rank sampling with independent reference checks, small codes only."""
from itertools import combinations
from math import comb, log2
from random import Random
from fractions import Fraction as F
from formulas import C,geom,require
from plant import eliminate,random_matrix

def get_mask(indices):
    return sum(1<<i for i in indices)

def conditional_B(n,x,A,s,m,rng):
    """Uniform quota set conditional on omitting s positions of the label."""
    r=n//2
    groups=[[i for i in range(n) if (A>>i)&1==a and (x>>i)&1==b]
            for a,b in [(1,1),(0,1),(1,0),(0,0)]]
    t,v=len(groups[0]),len(groups[1])
    options=[(t-i,v-s+i,m-t+i,r-m-v+s-i) for i in range(s+1)]
    cum=[];total=0
    for sizes in options:
        z=1
        for pool,size in zip(groups,sizes):
            z*=C(len(pool),size)
        total+=z;cum.append(total)
    if total==0:raise ValueError('quota incompatible with label')
    u=rng.randrange(total)
    sizes=options[next(i for i,b in enumerate(cum) if u<b)]
    return sum(get_mask(rng.sample(pool,size)) for pool,size in zip(groups,sizes))

def test_sampler():
    n=16;r=8;j=4;s=1;m=5
    print("n j t m #quota #matched #invertible_exact #invertible_of_512 rank_on_X")
    rng=Random(162026)
    for t in (2,3,4):
        rows,x=random_matrix(n,rng,j)
        yes=[i for i in range(n) if x>>i&1]
        no=[i for i in range(n) if not (x>>i&1)]
        A=get_mask(rng.sample(yes,t)+rng.sample(no,r-t))
        def invertible(B):
            return len(eliminate([h&B for h in rows],n)[1])==r
        sets=[get_mask(g) for g in combinations(range(n),r) if (get_mask(g)&A).bit_count()==m]
        require(len(sets)==comb(r,m)**2)
        valid=set(B for B in sets if (x&~B).bit_count()==s)
        require(F(len(valid),len(sets))==geom(n,j,t,m,s))
        good=sum(map(invertible,valid))
        hits=0
        for _ in range(512):
            B=conditional_B(n,x,A,s,m,rng)
            require(B in valid)
            hits+=int(invertible(B))
        require(abs(hits/512-good/len(valid))<.1)
        rank_x=len(eliminate([h&x for h in rows],n)[1])
        if rank_x<j-s:require(good==0)
        print(n,j,t,m,len(sets),len(valid),good,hits,rank_x)

def noise_check():
    n=4;r=2;H=range(1<<(n*r))
    print('n j p squared_L2')
    for j in (1,2,3):
        xs=[get_mask(v) for v in combinations(range(n),j)]
        def density(h):
            return F((1<<r)*sum(all(((h>>(n*i))&x).bit_count()%2==0 for i in range(r)) for x in xs),len(xs))
        for p in (F(0),F(1,16),F(1,4),F(1,2)):
            d=list(map(density,H))
            for i in range(n*r):
                d=[(1-p)*d[h]+p*d[h^(1<<i)] for h in H]
            sq=sum((a-1)**2 for a in d)/len(d)
            require(sq==((1+(1-2*p)**(2*j))**r-1)/len(xs))
            print(n,j,p,sq)
if __name__=='__main__':
    test_sampler()
    noise_check()
    n=4080;j=876
    u=log2(comb(n,j))-n//2
    print('n j log2(expected count iid) log2(accuracy advantage upper bound)')
    print(n,j,'%.10f %.10f'%(u,-2-u/2))
