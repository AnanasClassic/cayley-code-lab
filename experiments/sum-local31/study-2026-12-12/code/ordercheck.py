from prefixcheck import brute,independent_basis,lattice,dual,transpose,fact
from flatprefix import points
from orderlaw import *
import random,sys
def verify(m):
    count=targets=probs=available=strict=tight=0
    M=(1<<m)-1
    for lev in lattice(m)[0]:
        for W in lev:
            if W==1:continue
            R=independent_basis(W);k=len(R)
            J=transpose(R,m)
            S,r=brute(J)
            count+=1
            d=min(x.bit_count()for x in points(W)if x)
            pack=disjoint(J)
            assert pack[0]==k and sum(pack)==sum(x!=0 for x in J)
            bypack=packing(k,pack)
            exact=[m+1]*(k+1)
            for T,j in enumerate(r):exact[k-j]=min(exact[k-j],m-T.bit_count())
            base=combine(k,d,bypack)
            assert all(x<=y for x,y in zip(base,exact))
            for h in range(1,k+1):
                assert exact[h]>exact[h-1]
            for X in points(W):
                if X.bit_count()!=d:continue
                targets+=1
                assert r[X^M]==k-1
                for t,B in enumerate(S):
                    cnt=[0]*(min(d,t)+1)
                    for complement,n in B.items():
                        hits=(X&~complement).bit_count();cnt[hits]+=n
                        if t==k:continue
                        E=M&~complement
                        A=sum(1<<j for j in points(complement)if r[E|(1<<j)]>t)
                        assert A.bit_count()>=exact[k-t]
                        assert (A&X).bit_count()<=d-hits
                        available+=1
                    a=sum(cnt)
                    simple,m1=counts(d,base,t=t)
                    best,m2=counts(d,exact,t=t)
                    u=v=w=0
                    for y,z,p in zip(cnt,simple,best):
                        u+=y;v+=z;w+=p
                        assert u*m2>=a*w and w*m1>=v*m2
                        probs+=1
                        if u<a or v<m1:
                            if u*m2==a*w:tight+=1
                            else:strict+=1
    print(m,count,targets,available,probs,tight,strict,flush=True)

def numeric():
    rng=random.Random(92187)
    for i in range(300):
        b=rng.randint(10,10000);y=rng.randint(1,b)
        p=Fraction(y,b)
        if i%10==0:p=Fraction(1,1000+i)
        alpha=Fraction(1,i+2);r=repetitions(p,alpha)
        assert (1-p)**r<=alpha<(1-p)**(r-1)
        assert (1-p)**r<=fixed_miss(p,r)<=(1-p)**r+Fraction(1,1<<98)
    for k in range(1,51):
        for d in range(1,23):
            h=lower_profile(k,d)
            assert h[k]>=griesmer(k,d)
            q=spheres(k,d)
            if k>1:
                ball=lambda t:sum(comb(t,j)for j in range((d-1)//2+1))<=(1<<(t-k))
                ex=1-d%2
                assert ball(q-ex)
                if q-ex>k:assert not ball(q-ex-1)
            v,m=counts(d,h)
            assert v[0]==0
            for j in range(d+1):
                # Exact falling factorial moments of the number of unselected marks
                z=sum(y*comb(d-i,j) for i,y in enumerate(v))
                val=comb(d,j)
                for n in h[1:]:val*=n-j
                assert z==val
    print("rounding",300,"distribution and factorial moments",1100)

if __name__=="__main__":
    for m in range(1,7):verify(m)
    numeric()
