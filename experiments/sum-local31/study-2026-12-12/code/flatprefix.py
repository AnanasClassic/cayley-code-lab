"""Exact erasure law for random-order greedy on binary columns.

Input consists of the columns of a generator of the nullspace of the
tested matrix, and a marked coordinate set represented by a bit mask.
The output counts permutations by the number of marks LEFT after the
first t independent columns have been erased. Only standard Python.
"""
from functools import lru_cache
from math import comb,factorial
from fractions import Fraction
from collections import Counter

def points(bits):
    while bits:
        x=bits&-bits;yield x.bit_length()-1;bits^=x

def rank(items):
    B={}
    for i in items:
        while i:
            j=i.bit_length()-1
            if j in B:i^=B[j]
            else:B[j]=i;break
    return len(B)

def nullrows(columns):
    piv={};kernel=[]
    for i,c in enumerate(columns):
        v=1<<i
        while c:
            j=c.bit_length()-1
            if j in piv:
                u,y=piv[j];c^=u;v^=y
            else:
                piv[j]=c,v
                break
        if not c:kernel.append(v)
    return kernel

def transpose(rows,n):
    return [sum(((w>>i)&1)<<j for j,w in enumerate(rows))for i in range(n)]

def dual(columns):
    return transpose(nullrows(columns),len(columns))

@lru_cache(None)
def lattice(b):
    """All subspaces of F_2^b as masks of their points. Edges are covers."""
    if b<0 or b>7:raise ValueError('reference implementation supports nullity 0 to 7')
    full=(1<<(1<<b))-1
    levels=[[1]]
    up={};down={1:[]}
    for _ in range(b):
        nex=set()
        for V in levels[-1]:
            u=tuple(points(V));remaining=V^full;succ=[]
            while remaining:
                j=(remaining&-remaining).bit_length()-1
                coset=sum(1<<(j^i) for i in u)
                W=V|coset
                assert remaining&coset==coset
                remaining^=coset;succ.append(W);nex.add(W)
                down.setdefault(W,[]).append(V)
            up[V]=succ
        levels.append(sorted(nex))
    assert levels[-1]==[full]
    return levels,up,down

def setup(K,red):
    m=len(K);b=rank(K)
    if red<0 or red>>m or any(v<0 or v>=(1<<b)for v in K):
        raise ValueError('columns must use independent binary row coordinates; check mark mask')
    levels,up,down=lattice(b)
    mass=Counter(K);rc=Counter(K[i]for i in points(red))
    sizes={};count={}
    for lev in levels:
        for W in lev:
            sizes[W]=sum(mass[i]for i in points(W));count[W]=sum(rc[i]for i in points(W))
    return m,b,levels,up,down,sizes,count

@lru_cache(None)
def fact(n):
    return factorial(n)

def tails(m,levels,up,sizes,red,cap):
    # Polynomials B_W multiplied by the number of permutations outside W.
    B={levels[-1][0]:[1]}
    for lev in reversed(levels[:-1]):
        for W in lev:
            out=m-sizes[W];assert out>0
            v=[0]*(1+min(cap,len(levels)-W.bit_count().bit_length()))
            for V in up[W]:
                a=sizes[V]-sizes[W]
                if not a:continue
                q=red[V]-red[W]
                scale=fact(out-1)//fact(out-a)
                for j,u in enumerate(B[V]):
                    v[j]+=u*(a-q)*scale
                    if j+1<len(v):v[j+1]+=u*q*scale
            B[W]=v
    return B

@lru_cache(maxsize=65536)
def choose(n,k):
    return 0 if k<0 or k>n else comb(n,k)

def rank_polynomials(levels,down,sizes,red,d,k,cap):
    # Möbius inversion without storing all comparable pairs. The sum over
    # codimension i children of W is a sum over hyperplanes divided by 2^i-1.
    bands={}
    for j in range(d+1):
        for W in levels[j]:
            A=sizes[W];X=red[W];Y=A-X
            if A<k:continue
            base=[choose(X,i)*choose(Y,k-i)for i in range(cap+1)]
            grid=[base]
            if j:
                children=[bands[V]for V in down[W]if V in bands]
                for h in range(1,j+1):
                    coef=(1<<h)-1
                    prev=[0]*(cap+1)
                    for child in children:
                        if h>len(child):continue
                        for i,q in enumerate(child[h-1]):prev[i]+=q
                    if not any(prev):break
                    assert all(v%coef==0 for v in prev)
                    grid.append([v//coef for v in prev])
            bands[W]=grid
            if j==d:
                exact=base.copy()
                for h,block in enumerate(grid[1:],1):
                    mu=(-1)**h*(1<<(h*(h-1)//2))
                    for i,value in enumerate(block):exact[i]+=mu*value
                assert min(exact)>=0
                if any(exact):yield W,exact

def histogram(K,red,t,cap=None):
    m,b,L,up,down,size,num=setup(K,red)
    if not 0<=t<=m-b:raise ValueError('invalid prefix length')
    v=red.bit_count();out=v if cap is None else min(cap,v)
    if out<0:raise ValueError('negative threshold')
    if not t:return [0]*out+[fact(m)if v==out else 0]
    B=tails(m,L,up,size,num,out)
    result=[0]*(out+1)
    if t==m-b:
        for i,x in enumerate(B[1]):result[i]=x*(fact(m)//fact(m-size[1]))
    else:
        for d in range(b+1):
            k=m-b-t+d
            for W,a in rank_polynomials(L,down,size,num,d,k,min(k,out)):
                n=size[W]
                if n<=k:continue
                mult=fact(k)*(n-k)*(fact(m-k-1)//fact(m-n))
                for i,x in enumerate(a):
                    if x:
                        for j,y in enumerate(B[W]):
                            if i+j<=out:result[i+j]+=x*y*mult
    if out==v:assert sum(result)==fact(m)
    return result

def probability(K,red,t,cap):
    if cap<0:return Fraction()
    return Fraction(sum(histogram(K,red,t,cap)),fact(len(K)))

def scalar_product(columns,marks,t):
    # General multivariate law evaluated at arbitrary integer marks. Uses
    # direct accumulation over subspaces as an independent implementation.
    m=len(columns);b=rank(columns)
    assert len(marks)==m and 0<=t<=m-b
    L,up,down=lattice(b)
    ground={V:[i for i,x in enumerate(columns)if (V>>x)&1]for lev in L for V in lev}
    A={};B={};total=0
    for d in range(b,-1,-1):
        for V in L[d]:
            n=len(ground[V])
            if d==b:B[V]=1
            else:
                a=0
                for W in up[V]:
                    g=len(ground[W])
                    if g>n:
                        mass=sum(marks[i]for i in ground[W]if not(V>>columns[i]&1))
                        a+=mass*B[W]*(fact(m-n-1)//fact(m-g))
                B[V]=a
            z=[1]
            for i in ground[V]:
                z=[a+b0*marks[i]for a,b0 in zip(z+[0],[0]+z)]
            A[V]=z
    if t==0:return A[L[-1][0]][-1]*fact(m)
    for d,lev in enumerate(L):
        k=m-b-t+d
        for W in lev:
            n=len(ground[W])
            if n<=k:continue
            coeff=0
            for e in range(d+1):
                mu=(-1)**(d-e)*(1<<((d-e)*(d-e-1)//2))
                coeff+=mu*sum(A[V][k]for V in L[e]if (V&W)==V and k<len(A[V]))
            total+=coeff*B[W]*fact(k)*(n-k)*(fact(m-k-1)//fact(m-n))
    return total

