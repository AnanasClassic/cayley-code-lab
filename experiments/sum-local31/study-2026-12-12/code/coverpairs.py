"""Coverage by fresh uniformly permuted lists of at most three coordinate sets."""
from math import comb
from fractions import Fraction
from itertools import product
from functools import lru_cache
@lru_cache(maxsize=16384)
def miss2(n,d,m,a,u=-1):
    """Integer numerator at overlap u; minimum possible overlap is the default."""
    if u<0:u=max(0,2*m-n)
    if not(0<=m<=n and 0<=d<=n and max(0,2*m-n)<=u<=m and a>=0):raise ValueError((n,d,m,a,u))
    t=0
    for v in range(min(d,u)+1):
        for x in range(max(0,a+1-v),min(d-v,m-u)+1):
            t+=comb(u,v)*comb(m-u,x)*sum(comb(m-u,y)*comb(n-2*m+u,d-v-x-y)for y in range(max(0,a+1-v),min(d-v-x,m-u)+1))
    return t
def delta2(n,d,m,a,u):
    """Excess misses at overlap u compared with overlap u-1."""
    if not max(0,2*m-n)<u<=m:raise ValueError(u)
    return sum(comb(u-1,j)*comb(m-u,a-j)**2*comb(n-2*m+u-1,d-1-2*a+j)
               for j in range(max(0,1+2*a-d),a+1))
def balanced3(n,m):
    """All load-balanced triples with common size m, up to row/column permutations."""
    if 3*m<=n:
        yield (n-3*m,m,m,0,m,0,0,0)
    elif 3*m>=2*n:
        d=n-m
        yield (0,0,0,d,0,d,d,3*m-2*n)
    else:
        z=3*m-n;t=m-z
        for i in range(max(0,-t),z//3+1):
            for j in range(i,(z-i)//2+1):
                k=z-i-j
                yield (0,t+i,t+j,k,t+k,j,i,0)
def miss3(n,d,m,a,w):
    """Slow exact enumerator for arbitrary cell counts."""
    assert sum(w)==n and len(w)==8 and min(w)>=0
    assert all(sum(w[i]for i in range(8)if i&b)==m for b in (1,2,4))
    if min(d,m)<=a:return 0
    if n-d<m-a:return comb(n,d)
    if not w[0] and not w[7]:
        # q pairs and d-q singletons. A pair of type i misses position i.
        # j_i picked pairs of that type. Need >= a+1-q+j_i singletons there.
        lo=max(0,d-w[1]-w[2]-w[4],3*(a+1)-d)
        hi=min(d,w[6]+w[5]+w[3])
        v=0
        for q in range(lo,hi+1):
            c=a+1-q
            for i in range(min(q,w[6])+1):
                for j in range(max(0,q-i-w[3]),min(q-i,w[5])+1):
                    k=q-i-j
                    t=0
                    for x in range(max(0,c+i),1+min(w[1],d-q-max(c+j,0)-max(c+k,0))):
                        t+=comb(w[1],x)*sum(comb(w[2],y)*comb(w[4],d-q-x-y)for y in range(max(0,c+j),1+min(w[2],d-q-x-max(c+k,0))))
                    v+=comb(w[6],i)*comb(w[5],j)*comb(w[3],k)*t
        return v
    def rec(b,t,x,y,z):
        if b==0:return comb(w[0],t)if min(x,y,z)>a else 0
        if t==0:return int(min(x,y,z)>a)
        if min(x,y,z)+t<=a:return 0
        return sum(comb(w[b],i)*rec(b-1,t-i,x+i*bool(b&1),y+i*bool(b&2),z+i*bool(b&4))for i in range(min(w[b],t)+1))
    return rec(7,d,0,0,0)
def counts(n,d,m,a,b):
    if b==1:return (sum(comb(m,t)*comb(n-m,d-t)for t in range(a+1,d+1)),(n-m,m))
    if b==2:
        u=max(0,2*m-n)
        return miss2(n,d,m,a,u),(n-2*m+u,m-u,m-u,u)
    if b!=3:raise ValueError(b)
    return min((miss3(n,d,m,a,w),w)for w in balanced3(n,m))
def quick():
    from assure import chance
    bins={};top={}
    for n in (12,18,24,30,36):
        for m in range(n//3+2,2*n//3-1):
            A=list(balanced3(n,m))
            if len(A)<3:continue
            for d in range(2,min(15,n)+1):
                for a in range(min(5,d,m)):
                    B=[miss3(n,d,m,a,x)for x in A]
                    mn=min(B)
                    if mn==max(B):continue
                    kind='both' if mn==B[0]==B[-1]else 'edge'if B[0]==mn else 'center' if B[-1]==mn else 'third'
                    bins[kind]=bins.get(kind,0)+1
                    h=(min(B[0],B[-1])-mn)/max(1,mn) if kind=='third' else (max(B[0],B[-1])-mn)/max(1,mn)
                    if kind not in top or h>top[kind][0]:top[kind]=(h,(n,d,m,a),A[B.index(mn)],B)
    print(bins)
    for k,v in top.items():print(k,*v[:3],v[3][:10],v[3][-1])
if __name__=="__main__":quick()

def cell3(n,m,i,j):
    z=3*m-n;t=m-z;k=z-i-j
    return (0,t+i,t+j,k,t+k,j,i,0)
def symmetric(n,m,b):
    if b not in (1,2,3)or not(0<=m<=n):raise ValueError((n,m,b))
    if b==1:return (n-m,m)
    if b==2:
        u=max(0,2*m-n);return (n-2*m+u,m-u,m-u,u)
    if 3*m<=n or 3*m>=2*n:return next(balanced3(n,m))
    z=3*m-n
    return cell3(n,m,z//3,(z-z//3)//2)
def first_differences(v):
    row=list(v);out=[]
    while row:
        out.append(row[0]);row=[w-z for z,w in zip(row,row[1:])]
    return out
def shift(v):
    # All forward differences at the next integer.
    for i in range(len(v)-1):v[i]+=v[i+1]
def optimal3(n,d,m,a):
    """Minimum over *all* triples. Newton differences avoid full recomputation."""
    if not(n<3*m<2*n):return counts(n,d,m,a,3)
    z=3*m-n
    offset=max(0,z-m);length=z-3*offset
    if length<d or length<10:return counts(n,d,m,a,3)
    # The number is a polynomial of total degree at most d in any two
    # cell parameters, since each binomial C(count,j) has degree j.
    u=[]
    for i in range(d+1):
        u.append(first_differences([miss3(n,d,m,a,cell3(n,m,offset+i,offset+j))for j in range(d+1-i)]))
    state=[first_differences([u[i][j] for i in range(d+1-j)])for j in range(d+1)]
    best=None
    for i in range(length//3+1):
        row=[q[0]for q in state]
        for j in range(1+(length-i)//2):
            if j>=i and (best is None or row[0]<best[0]):
                best=row[0],cell3(n,m,i+offset,j+offset)
            shift(row)
        for q in state:shift(q)
    return best
@lru_cache(maxsize=16384)
def from_cells(n,d,m,a,w):
    if len(w)==2:
        from assure import chance
        return chance(n,d,m,a)
    if len(w)==4:
        assert sum(w)==n and w[3]+w[2]==w[3]+w[1]==m
        return 1-Fraction(miss2(n,d,m,a,w[3]),comb(n,d))
    if len(w)==8:return 1-Fraction(miss3(n,d,m,a,w),comb(n,d))
    raise ValueError(w)
def choose(n,d,m,a,b):
    if b in ('one','two','three'):return symmetric(n,m,('one','two','three').index(b)+1)
    if b=='best3':return optimal3(n,d,m,a)[1]
    if b=='pick':
        # Compare (miss probability)^(1/b) by raising to a common sixth power.
        ordered=[symmetric(n,m,i)for i in (1,2,3)]
        return min(ordered,key=lambda w:(1-from_cells(n,d,m,a,w))**(6//(len(w).bit_length()-1)))
    raise ValueError(b)
