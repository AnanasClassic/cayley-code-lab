from wincover import *
import collections,sys,math,csv
def test(S,W):
    z=reduce_schedule(S,W)
    if 'miss'in z:return z
    assert brute(S,W)is None and brute(z['schedule'],W)is None
    return z
def sample():
    rng=random.Random(6311732)
    counts=collections.Counter();p=0
    for _ in range(5200):
        n=rng.randrange(1,13);W=rng.randrange(n+1);m=rng.randrange(1,n+1)
        widths=[m if _%2 else rng.randint(1,n)for i in range(n)]
        S=[]
        for i,k in enumerate(widths):
            Q=[]
            for j in range(rng.randrange(5)):
                s=[rng.randrange(2)for t in range(k)]
                q=cumulative(s)
                if rng.randrange(3)==0:q=tuple(y+rng.randint(-1,1)for y in q)
                Q.append(q)
            S.append(Q)
        s=test(S,W);p=max(s['passes'],p)
        if 'miss'in s:counts['rejected']+=1
        else:counts['covered']+=1
        if _%2:
            if 'miss'not in s:
                v=price(s['schedule']);assert v>=lower(n,m,W)
                if n%m==0:assert v>=transversal(n//m,m,W)
    print("sampled",counts,"max passes",p)
def ip_price(n,m,W,inc=False):
    """Direct 0/1 program in the original pattern variables."""
    from scipy.optimize import milp,LinearConstraint
    import numpy as np
    from scipy.sparse import lil_matrix
    entries=[];loc=list(product((0,1),repeat=m))
    ids={x:i for i,x in enumerate(loc)}
    for i in range(n):
        for j,x in enumerate(loc):
            for k,b in enumerate(x):
                if not b:continue
                p=list(x);p[k]=0
                # All single deletions, plus moving a one to the right in prefix ideals
                entries.append((i*len(loc)+j,i*len(loc)+ids[tuple(p)]))
                if not inc and k+1<m and x[k+1]==0:
                    p[k+1]=1;entries.append((i*len(loc)+j,i*len(loc)+ids[tuple(p)]))
    M=lil_matrix((len(entries)+comb(n,W),n*len(loc)))
    lower=np.zeros(M.shape[0])
    for j,(r,s) in enumerate(entries):
        M[j,r]=-1;M[j,s]=1
    for j,x in enumerate(exact(n,W),len(entries)):
        lower[j]=1
        for i in range(n):M[j,i*len(loc)+ids[rotate(x,i)[:m]]]=1
    M=M.tocsr()
    res=milp(c=np.ones(M.shape[1]),integrality=1,bounds=(0,1),constraints=LinearConstraint(M,lower,np.inf),
             options={'mip_rel_gap':0.0})
    assert res.success and abs(res.fun-round(res.fun))<1e-5 and (M@np.rint(res.x)>=lower).all()
    return round(res.fun)
def checkednormal(n):
    v=inc=nodes=0
    with open('tables/windows-exact.csv','w')as f:
        out=csv.writer(f);out.writerow("n m W minimum aligned_cost hinge_bound quota_charge reference priority".split())
        for N in range(1,n+1):
            for W in range(N+1):
                for m in range(1,N+1):
                    cost,(ref,order,S)=optimum(N,m,W);L=lower(N,m,W)
                    assert price(S)==cost and L<=cost<=min(2**m,charge(N,m,1,W))
                    assert 'miss'not in test(S,W)
                    if N%m==0:assert cost==transversal(N//m,m,W)
                    if N<=6:val,q=brute_min(N,m,W)
                    else:val,q=ip_price(N,m,W),0
                    assert val==cost,(N,m,W,val,cost)
                    nodes+=q;v+=1
                    if N%m==0:
                        if N<=6:val,q=brute_min(N,m,W,True)
                        else:val,q=ip_price(N,m,W,True),0
                        assert val==cost
                        inc+=1;nodes+=q
                    out.writerow([N,m,W,cost,cost if N%m==0 else '',str(L),charge(N,m,1,W),''.join(map(str,ref)),' '.join(map(str,order))])
            print('through',N,'prices',v,inc,'comparison nodes',nodes,flush=True)
def checkedquota():
    num=tops=0;greatest=0
    for n in range(1,25):
        for h in range(1,n+1):
            if n%h:continue
            a=n//h
            for b in range(1,a+1):
                for W in range(n+1):
                    v=charge(a,b,h,W);S=quota(a,b,h,W)
                    assert v==price(S) and v<=basic(a,b,h,W)
                    assert v>=lower(n,h*b,W)
                    num+=1
                    if n<=11:assert 'miss'not in test(S,W)
                    if b*W%a==0:
                        t=b*W//a
                        def layer(test):
                            v=[1]
                            for q in test:
                                if q<0:return 0
                                v=[x+y for x,y in zip(v+[0],[0]+v)][:q+1]
                            return v[t]if len(v)>t else 0
                        assert sum(layer(Q[0]) for Q in S if Q)==comb(h*b,t)
                        tops+=1
    print('quota profiles',num,'integer chords',tops)
def examples():
    for n,m,W in [(11,5,3),(12,6,4),(97,53,13),(128,64,16),(151,96,23),(256,143,32),(512,256,64),(1024,503,123)]:
        g=gcd(n,m)
        A=charge(n,m,1,W);U=basic(n,m,1,W);L=lower(n,m,W)
        T=transversal(n//m,m,W) if g==m else None
        print(n,m,W, "%.5g %.5g %.5g %.4f %.5g"%(U,A,L,U/A,A/L),T)
if __name__=="__main__":
    examples()
    if 'small'in sys.argv:checkednormal(7)
    else:
        sample();checkednormal(8);checkedquota()
