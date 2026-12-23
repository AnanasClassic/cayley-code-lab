"""Pointwise transition bounds from shortened subcodes and their supports."""
from flatprefix import rank,lattice,points,transpose
from math import comb
from fractions import Fraction
from functools import lru_cache

def guaranteed(K,X):
    # Number of erasures in X in every full primal basis.
    return X.bit_count()-rank(K[i]for i in points(X))

def hyper_cdf(N,M,t,a):
    # Probability of leaving at most a marked positions when t are drawn.
    if min(N,M,t,N-t,N-M)<0:raise ValueError((N,M,t))
    return Fraction(sum(comb(M,i)*comb(N-M,t-i)for i in range(max(0,M-a),min(M,t)+1)),comb(N,t))

def simple(K,X,t,a):
    v=X.bit_count();u=len(K)-v
    Y=((1<<len(K))-1)^X
    lo=guaranteed(K,X);w=guaranteed(K,Y)
    # a is the maximum remaining target count. All draws sampled from
    # a smaller population retain at most their true number of marks.
    return hyper_cdf(lo+u,lo,t,a-v+lo),hyper_cdf(v+w,v,t,a)

def profile(K,X):
    # Reference implementation of the two support budgets. Each H_T-kernel
    # subspace gives an upper bound on the number of dependent marks.
    m=len(K);b=rank(K);rows=transpose(K,b)
    supp=[0]*(1<<b)
    for i in range(1,len(supp)):
        v=(i&-i).bit_length()-1
        supp[i]=supp[i^(1<<v)]^rows[v]
    Y=((1<<m)-1)^X
    def frontier(levels):
        v=X.bit_count();u=m-v
        val={}
        bad=sum(1<<j for j,s in enumerate(supp)if j>0 and not(s&X))
        for d in range(1,b+1):
            arg=[]
            for W in levels[d]:
                if W&bad:continue
                q=0
                for j in points(W):q|=supp[j]
                a=(q&X).bit_count()-d;h=(q&Y).bit_count()
                assert 0<=a<=v-d and 0<=h<=u
                arg.append((a,h))
            if not arg:break
            last=u+1;F=[]
            for a,h in sorted(arg):
                if h<last:F.append((a,h));last=h
            val[d]=F
        return val
    return frontier(lattice(b)[0])

def slack(F,x,y):
    # Maximum support-bound deficit at a current state.
    return max([0]+[d for d,grid in F.items()if any(a<=x and h<=y for a,h in grid)])

def transitions(K,X):
    m=len(K);Y=((1<<m)-1)^X
    P=profile(K,X);Q=profile(K,Y)
    v=X.bit_count();u=m-v
    @lru_cache(None)
    def limits(x,y):
        nx=v-x;ny=u-y
        a=max(0,nx-slack(P,x,y));b=max(0,ny-slack(Q,y,x))
        # At a feasible state the process has not stopped.
        # If only marked elements remain, or only unmarked ones, it is deterministic.
        return (a,a+ny)if ny else (1,1),(nx,nx+b)if nx else (0,1)
    return limits

def cdf_bounds(K,X,t,a,rational=False):
    if not 0<=t<=len(K)-rank(K):raise ValueError(t)
    v=X.bit_count();u=len(K)-v
    if a<max(0,v-t):return 0,0
    if a>=v:return 1,1
    f=transitions(K,X)
    def run(idx):
        w={0:Fraction(1)if rational else 1.0}
        for i in range(t):
            q={}
            for x,p in w.items():
                if not p:continue
                k,d=f(x,i-x)[idx];other=p*k/d
                if k<d:q[x]=q.get(x,0)+(p-other)
                if k:q[x+1]=q.get(x+1,0)+other
            w=q
        return sum(p for x,p in w.items()if x>=v-a)
    return run(0),run(1)

