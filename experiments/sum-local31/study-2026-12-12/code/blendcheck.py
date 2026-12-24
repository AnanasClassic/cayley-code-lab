from blendmean import *
from operator import xor
from functools import reduce
from itertools import combinations as choose,product
def labels(d,L,independent=True):
    for x in choose(range(1,1<<d),L-1):
        if not independent or len({reduce(xor,q,0) for i in range(L) for q in choose(x,i)})==1<<(L-1):
            yield (0,)+x
def edges(E):
    return sorted({a^b for a,b in choose(E,2)},key=int.bit_count)
def evaluate(L,R,r,h,p,tau,K,P):
    # Independent exhaustive enumeration of all left payloads. Given each
    # right message its payload runs independently through every value.
    d=L-1;e=R-1
    counts=collections.Counter()
    digits=list(product(range(1<<r),repeat=d))
    def score(E):
        res=collections.Counter()
        for row in digits:
            b=collections.Counter()
            for u in edges(E):
                a=reduce(xor,[x for i,x in enumerate(row)if (u>>i)&1],0)
                bucket=a% (1<<h)
                if b[bucket]<K:
                    res[u.bit_count(),a]+=1;b[bucket]+=1
        return res
    qm=[tuple(t)for t in choose(range(1<<h),P)]
    best=[0]*(r+5)
    right=set(tuple(a.bit_count()for a in edges(s))for s in labels(e,R))
    for E in labels(d,L):
        S=score(E)
        for Z in qm:
            H=collections.Counter()
            for (w,a),mult in S.items():
                for v in range(1<<r):
                    z=a^v
                    if z%(1<<h)in Z and ((z>>h)%(1<<p)).bit_count()<=tau:H[w+z.bit_count()]+=mult
            for profile in right:
                counts['profiles']+=1
                for W in range(2,r+5):
                    s=sum(c for j,c in H.items()for u in profile if j+u<=W)
                    best[W]=max(best[W],s)
    for W in range(2,r+5):
        mu=expected(r,L,R,h,K,P,tau,W,p)
        assert Q(best[W],len(digits)*(1<<r))==mu,(L,R,r,h,p,tau,K,P,W,best[W],mu)
    print('templates',L,R,r,h,p,tau,K,P,dict(counts))
def full(L,R,r,h,p,tau,K,P):
    # Enumerate (not sample) all systematic matrices. A pair containing
    # the zero message is inserted after every pair of nonzero labels.
    d=L-1; k=d+R-1
    X=[(1<<i)|(1<<j)for i,j in choose(range(d),2)]+[1<<i for i in range(d)]
    Y=[(1<<i)|(1<<j)for i,j in choose(range(d,k),2)]+[1<<i for i in range(d,k)]
    q=masks(h,P,'ball')
    t=collections.Counter();u=collections.Counter()
    bits=0;events=0
    for A in product(range(1<<r),repeat=k):
        rows=[0]
        for x in A:rows+= [a^x for a in rows]
        B=[[]for _ in range(1<<h)]
        for x in X:B[rows[x]%(1<<h)].append(x)
        minimum=999
        for y in Y:
            for z in q:
                for x in B[(rows[y]%(1<<h))^z][-K:]:
                    b=x^y
                    if ((rows[b]>>h)%(1<<p)).bit_count()<=tau:
                        w=b.bit_count()+rows[b].bit_count()
                        minimum=min(minimum,w);t[w]+=1;events+=1
        u[minimum]+=1;bits+=1
    for W in range(r+5):
        mean=Q(sum(v for j,v in t.items() if j<=W),bits)
        freq=Q(sum(v for j,v in u.items() if j<=W),bits)
        mu=expected(r,L,R,h,K,P,tau,W,p)
        full=expected(r,L,R,h,comb(L,2),P,tau,W,p)
        assert mu==mean and mu-full*full/2<=freq<=mu
    print('all matrices',L,R,r,h,p,tau,K,P,bits,events)
def bound():
    v=0
    for h in range(1,10):
        for cap in (1,2,3,4,8,16,32):
            for L in range(2,65):
                T,U=loads(L,h,cap,64)
                target=min((1<<h)*cap,comb(L,2))
                assert U<=min(T,L-1)and T<=target
                assert float(T/target)>=1-math.sqrt((1-2**(-h))/cap)/2-1e-14
                v+=1
    print('occupancy bounds',v)
if __name__=='__main__':
    full(3,3,4,2,1,0,1,3)
    full(4,4,3,2,1,1,2,2)
    full(2,5,3,2,1,0,1,2)
    evaluate(3,4,4,2,2,1,1,3)
    evaluate(4,4,4,2,2,0,2,2)
    evaluate(5,3,2,1,1,0,2,1)
    bound()
