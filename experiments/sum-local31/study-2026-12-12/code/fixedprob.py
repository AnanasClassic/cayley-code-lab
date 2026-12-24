"""Per-code success bounds for an independently permuted pair table.
A is the list of residual rows represented by integers, S the target message.
The diagnostic never supplies a word to a running search.
"""
from fractions import Fraction as Q
from itertools import permutations,combinations,chain
from math import comb,factorial,sqrt
from collections import Counter
import random

def bits(x):
    while x:
        a=x&-x;yield a;x-=a
def choose(n,k):return comb(n,k)if 0<=k<=n else 0
def residual(A,u):
    y=0
    for bit in bits(u):y^=A[bit.bit_length()-1]
    return y
def records(a):
    for i,x in enumerate(a):
        for y in a[:i]:yield x+y
    yield from a
def partitions(S,k,l,m):
    t=S.bit_count()
    if not 2<=t<=4:return
    for u in (1,2):
        v=t-u
        if not (1<=v<=2 and u<=l and v<=m):continue
        beta=Q(comb(l,u)*comb(m,v),comb(k,t)*comb(t,u))
        for z in combinations(bits(S),u):yield sum(z),beta
def terms(A,r,l,m,S,h,p,tau,offsets):
    k=len(A);t=S.bit_count()
    assert k>=l+m and S<1<<k and h+p<=r and len(set(offsets))==len(offsets)
    R=residual(A,S);b=R.bit_count()
    for delta,n in Counter(x.bit_count()for x in offsets).items():
        pi=Q(n*sum(choose(p,v)*choose(r-h-p,b-v-delta)for v in range(tau+1)),comb(r,b))
        if not pi:continue
        for U,beta in partitions(S,k,l,m):
            u=U.bit_count();y=residual(A,U)
            members=[i for i in range(k) if ((S^U)>>i)&1==0]
            count=Counter()
            for a,i in enumerate(members):
                for j in [None]+members[:a]:
                    V=1<<i
                    if j!=None:V+=1<<j
                    if V==U:continue
                    s=(V&~U).bit_count()
                    if s>l-u:continue
                    D=y^A[i]^(A[j]if j!=None else 0)
                    count[V.bit_count(),s,(D&R).bit_count(),(D&~R).bit_count()]+=1
            g=[Q(0)]*3
            for (j,s,a,c),v in count.items():
                g[j]+=Q(v*comb(l-u,s)*comb(b-a,delta)*comb(r-b-c,h-delta),
                        comb(k-t,s)*comb(b,delta)*comb(r-b,h-delta))
            yield U,delta,beta*pi,g[1],g[2]
def survival(K,u,n1,n2):
    y=1+n1+n2
    pr=max(Q(0),1-(n1/2 if u==1 else n1+n2/2)/K)
    j=K+sqrt(K*(K-1))
    alt=1-(y-1)/(sqrt(K)+sqrt(K-1))**2 if y<j else K/y
    return pr,alt
def evaluate(A,r,l,m,S,h,p,tau,offsets,K):
    a=Q(0);b=Q(0);c=0.
    for U,delta,prob,n1,n2 in terms(A,r,l,m,S,h,p,tau,offsets):
        v,w=survival(K,U.bit_count(),n1,n2)
        a+=prob;b+=v*prob;c+=w*prob
    return b,c,a

def enumerated(A,r,l,m,S,h,p,tau,offsets):
    # Enumerate left permutations, active right sets, and all ordered
    # address and signature samples. Do not rely on the formula for loads.
    k=len(A);R=residual(A,S)
    options=[]
    for I in permutations(range(r),h+p):
        a=sum(1<<j for j in I[:h])
        f=sum(1<<j for j in I[h:])
        raw=sum(((R>>j)&1)<<i for i,j in enumerate(I[:h]))
        if raw in offsets and (R&f).bit_count()<=tau:options.append((raw.bit_count(),a))
    counts=Counter(options);den=factorial(r)//factorial(r-h-p)
    outcome={};positions=list(bits((1<<k)-1))
    total=0
    for U0 in permutations(positions,l):
        left=sum(U0)
        mult=sum((S&~left)&~sum(z)==0 for z in combinations([u for u in positions if not left&u],m))
        total+=den*comb(k-l,m)
        U=S&left
        if not mult or not 1<=U.bit_count()<=2 or not 1<=(S^U).bit_count()<=2:continue
        L=list(records(U0));i=L.index(U)
        relative=[residual(A,a)^residual(A,U) for a in L]
        for (d,a),c in counts.items():
            n1=n2=late=0
            for j,Y in enumerate(L):
                if j==i or relative[j]&a:continue
                if Y.bit_count()==1:n1+=1
                else:n2+=1
                late+=int(j>i)
            outcome.setdefault((U,d),Counter())[n1,n2,late]+=mult*c
    return outcome,total
def test():
    rng=random.Random(82746016);events=conditions=tests=matrices=0
    for k,r,l,m,h,p,tau,off in [(5,4,3,2,1,1,1,(0,)),(6,5,3,2,2,2,1,(0,1,2)),
            (7,5,3,3,1,3,1,(1,0)),(6,6,4,2,2,2,2,(0,3))]:
        for it in range(4):
            A=[[0]*k,[1+(j%3)for j in range(k)],[1<<((j+2)%r)for j in range(k)],[rng.getrandbits(r)for _ in range(k)]][it]
            matrices+=1
            for S in range(1,1<<k):
                if S.bit_count()>4:continue
                a=list(terms(A,r,l,m,S,h,p,tau,off))
                b,den=enumerated(A,r,l,m,S,h,p,tau,off)
                assert len(a)==len(b)
                for U,d,c,n1,n2 in a:
                    g=b[U,d];count=sum(g.values())
                    s=U.bit_count()
                    assert c==Q(count,den)
                    for i,y in enumerate((n1,n2,n1/2 if s==1 else n1+n2/2)):
                        assert sum(ns[i]*z for ns,z in g.items())==count*y
                    for K in (1,2,3,5):
                        u,v=survival(K,s,n1,n2)
                        assert count*u<=sum(z for (i,j,w),z in g.items()if w<K)
                        assert count*v<=sum(min(1,K/(i+j+1))*z for (i,j,w),z in g.items())+1.e-7
                        tests+=1
                    conditions+=1
                events+=den
    print(matrices,'matrices',events,'split and observation choices',conditions,'positive conditional events',tests,'capacity checks')
if __name__=='__main__':test()
