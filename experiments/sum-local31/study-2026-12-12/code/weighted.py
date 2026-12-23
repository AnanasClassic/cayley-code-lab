"""Exact expected number of hits in one fresh systematic table on weighted coordinates.
All internal arithmetic, including the performance ratio, is integral or rational.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from math import comb
from blendmean import loads,masks,C
@lru_cache(maxsize=256)
def factors(k,r,L,h,K,P,p,tau,typ='ball'):
    R=k-L
    assert min(L,R)>=2 and 0<=tau<=p<=r-h and 1<=P<=1<<h and h>=1
    T,U=loads(L,h,K)
    V=R-1;cntL=[0,U,T-U];cntR=[0,V,comb(R,2)-V]
    occ=[Q(0)]*5
    for i in (1,2):
        for j in (1,2):occ[i+j]+=Q(cntL[i]*cntR[j],comb(k,i+j))
    w=Counter(m.bit_count()for m in masks(h,P,typ))
    passed=[Q(sum(u*comb(p,s)*C(r-h-p,t-a-s)for a,u in w.items()for s in range(tau+1)),comb(r,t))for t in range(r+1)]
    assert max(occ)<=1 and max(passed)<=1
    return tuple(occ),tuple(passed)
def coeffs(v,B,J):
    # Number of subsets by cardinality and weighted size.
    g=[[0]*(B+1)for _ in range(J+1)]
    g[0][0]=1
    for a,c in Counter(v).items():
        assert a>=1
        for j in range(J,-1,-1):
            for d,z in enumerate(g[j]):
                if not z:continue
                for u in range(1,min(c,J-j,(B-d)//a)+1):g[j+u][d+u*a]+=z*comb(c,u)
    return g
def volumes(F,R,W,d):
    assert W>=0 and 1<=d<=len(F)
    X=coeffs(F,W,d);Y=coeffs(R,W,min(len(R),W))
    for row in Y:
        for i in range(1,W+1):row[i]+=row[i-1]
    result={}
    for j in range(d+1):
        for b,v in enumerate(Y):
            if j+b>W:continue
            if (val:=sum(u*v[W-c]for c,u in enumerate(X[j])if u)):result[j,b]=val
    return result
def count(F,R,W,alpha,gamma):
    k=len(F);r=len(R);d=len(alpha)-1
    assert len(gamma)==r+1 and all(v>=0 for v in alpha+gamma)
    prob=Q(0);upper=Q(0)
    for (j,b),v in volumes(F,R,W,d).items():
        a=min(d,j+b)
        val=alpha[j]*gamma[b]
        bound=max(alpha[u]*gamma[j+b-u]for u in range(j,a+1))
        prob+=val*v
        upper+=bound*v
    assert prob<=upper
    return Q(prob,1<<r),Q(upper,1<<r)
def analyze(F,R,W,L,h,K,P,p,tau,typ='ball'):
    k=len(F);r=len(R)
    return count(F,R,W,*factors(k,r,L,h,K,P,p,tau,typ))
def certificate(F,R,W,L,h,K,P,p,tau):
    assert min(F)>=max(R)
    mu,ub=analyze(tuple(F),tuple(R),W,L,h,K,P,p,tau)
    # Pairwise Bonferroni bound for the untruncated candidate set.
    n=tuple([Q(0)]*2+[Q((L-1)*(len(F)-L-1),comb(len(F),2)),
                             Q((L-1)*comb(len(F)-L-1,2)+(len(F)-L-1)*comb(L-1,2),comb(len(F),3)),
                             Q(comb(L-1,2)*comb(len(F)-L-1,2),comb(len(F),4))])
    # Condition on the random split in Bonferroni. Uniform bound is
    # the sum over ALL information messages of weight 2,3,4 before filters.
    top,_=count(F,R,W,(0,0,1,1,1),(1,)*(len(R)+1))
    occ,g=factors(len(F),len(R),L,h,K,P,p,tau)
    # A tighter uniform bound for a split follows from a light-cost
    # relaxation or using the sum over ALL messages WITH filters.
    if len(set(R))==1:
        # With equal residual costs the conditional sum is independent
        # of the ordering of the sampled residual positions.
        top2,_=count(F,R,W,(0,0,1,1,1),g)
    else:top2=top
    uncap,_=count(F,R,W,n,g)
    assert mu<=uncap<=top2<=top
    err=top2*uncap/2
    return mu,ub,max(Q(0),mu-err),uncap,top2
def report():
    rows=[]
    for N,k,u,w in [(360,180,72,48),(360,180,72,40),(300,150,60,40),(390,137,78,72),(390,234,78,38),(300,150,0,40)]:
        r=N-k;v=[2]*u+[1]*(N-u);F=v[:k];R=v[k:];L=k//2
        for K,P,t in [(8,8,18),(32,1,19)]:
            h=round(__import__('math').log2(comb(L,2)))-int(__import__('math').log2(K))
            arg=L,h,K,P,64,t
            a,b,c,d,e=certificate(F,R,w,*arg)
            # Randomly positioned information set, with exact hypergeometric weights.
            lo=max(0,u-r);hi=min(k,u);q=Q(0);mx=Q(0)
            for i in range(lo,hi+1):
                m=[2]*i+[1]*(k-i);s=[2]*(u-i)+[1]*(r-u+i)
                x,y=analyze(m,s,w,*arg)
                assert y<=b and x<=b
                q+=x*Q(comb(k,i)*comb(r,u-i),comb(N,u))
                mx=max(mx,x)
            out=dict(classes=N,k=k,repeated=u,W=w,L=L,h=h,K=K,P=P,tau=t,mean=float(a),mean_random=float(q),gain=float(a/q),
                max_relative=float(a/mx),cert_mean=float(a/b),cert_probability=float(c/b),uncapped=float(d),allfiltered=float(e))
            print(N,k,u,w,h,K,P,*[f'{z:.9g}'for z in list(out.values())[9:]],flush=True)
            rows.append(out)
    import csv
    with open('tables/weighted-bounds.csv','w')as f:
        x=csv.DictWriter(f,fieldnames=rows[0]);x.writeheader();x.writerows(rows)
if __name__=='__main__':report()
