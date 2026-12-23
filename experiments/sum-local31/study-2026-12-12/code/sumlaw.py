"""Exact greedy prefixes by convolution over independent blocks."""
from flatprefix import *
from math import prod
from collections import defaultdict
def component_data(rows,n,red):
    # rows generate the relation code in ambient length n.
    basis={};parent=list(range(n))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for v in rows:
        if v<0 or v>>n:raise ValueError(v)
        for j in sorted(basis):
            if (v>>j)&1:v^=basis[j]
        if v:
            j=(v&-v).bit_length()-1
            for i in basis:
                if (basis[i]>>j)&1:basis[i]^=v
            basis[j]=v
    for i,x in basis.items():
        for j in points(x):parent[root(j)]=root(i)
    groups=defaultdict(list)
    for i in range(n):groups[root(i)].append(i)
    for g in groups.values():
        sub=[basis[i] for i in g if i in basis]
        c=[sum(((s>>j)&1)<<i for i,s in enumerate(sub))for j in g]
        yield c,sum(((red>>j)&1)<<i for i,j in enumerate(g))

def block(K,X):
    m,b,L,up,down,size,num=setup(K,X)
    v=X.bit_count();B=tails(m,L,up,size,num,v)
    # Store coefficients of the two generating polynomials at common scale m!.
    val=defaultdict(int);mass=defaultdict(int)
    for d,level in enumerate(L):
        for j in range(m-b+1):
            k=d+j
            for W,a in rank_polynomials(L,down,size,num,d,k,min(k,v)):
                n=size[W];scale=fact(m)//fact(m-n)
                for q,x in enumerate(a):
                    for y,z in enumerate(B[W]):
                        t=x*z
                        if not t:continue
                        key=(d,j,q+y)
                        val[key]+=t*scale;mass[key]+=t*scale*(n-k)
    return [(d,j,w,q,mass[d,j,w])for (d,j,w),q in val.items()]

def all_prefixes(blocks,cap=None,selected=False,skip=None):
    """Integer counts with either erased ('selected') or remaining marks.
    'skip' requests only a single t. Blocks are (dual columns, marks).
    """
    blocks=list(blocks)
    m=sum(len(K)for K,X in blocks)
    b=sum(rank(K)for K,X in blocks)
    s=m-b;v=sum(X.bit_count()for K,X in blocks)
    if cap is None:cap=v
    if skip is not None and not 0<=skip<=s:raise ValueError('prefix')
    limit=s if skip is None else s-skip
    scale=1;D={(0,0,0):1};E={(0,0,0):0}
    future=s
    for K,X in blocks:
        scale*=fact(len(K));cnt=X.bit_count();future-=len(K)-rank(K)
        A=defaultdict(int);L=defaultdict(int)
        for rank1,k,w,Y,Z in block(K,X):
            color=cnt-w if selected else w
            if color>cap or k>limit:continue
            for key,t in D.items():
                a,c,x=key
                if x+color>cap or c+k>limit:continue
                if skip!=None and c+k+future<limit:continue
                new=a+rank1,c+k,x+color
                A[new]+=t*Y
                L[new]+=E[key]*Y+t*Z
        D=A;E=L
    out=[[0]*(min(cap,v)+1)for t in range(s+1)]
    if selected or v<=cap:out[0][0 if selected else v]=fact(m)*scale
    for (d,j,w),q in E.items():
        k=d+j
        if q:
            assert k<m and j<s
            out[s-j][w]+=q*fact(k)*fact(m-k-1)
    for t,P in enumerate(out):
        if skip is not None and skip!=t:continue
        for i,z in enumerate(P):
            assert z%scale==0
            P[i]=z//scale
        if cap>=v:assert sum(P)==fact(m)
    return out if skip is None else out[skip]

