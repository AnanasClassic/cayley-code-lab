from prefixcheck import brute,independent_basis,lattice,dual,transpose,fact
from prefixextreme import *
import sys

@lru_cache(None)
def limits(v,l,u,d,t,h,counts):
    g=t-h+1
    f=[Fraction(a,comb(u,i))for i,a in enumerate(counts)]if counts else None
    return lower(v,l,u,d,t,h),lower(v,l,u,d,t,h,f)

def run(m,short):
    count=events=strict=sharp=improved=steps=powers=0
    M=(1<<m)-1
    for lev in lattice(m)[0]:
        for W in lev:
            R=independent_basis(W)
            if short and m>=5 and count>=6:break
            C=dual(transpose(R,m));S,r=brute(C)
            s=r[M]
            count+=1
            for X in range(1<<m):
                Y=M^X;u=Y.bit_count();d=r[Y];l=s-d
                v=sum(r[Y|(1<<i)]>d for i in points(X))
                if not l:continue
                ranks=[[0]*(u+1)for _ in range(d+1)]
                A=Y
                while True:
                    ranks[r[A]][A.bit_count()]+=1
                    if not A:break
                    A=(A-1)&Y
                for j in range(d-1,0,-1):
                    for i in range(u+1):ranks[j][i]+=ranks[j+1][i]
                for t in range(1,s+1):
                    b=[0]*(t+1)
                    for B,p in S[t].items():b[(X&~B).bit_count()]+=p
                    for h in range(max(t-d+1,1),min(l,t)+1):
                        z,q=limits(v,l,u,d,t,h,tuple(ranks[t-h+1]))
                        good=sum(b[h:])
                        assert z<=q and q.numerator*fact(m)<=good*q.denominator,(m,W,X,t,h,good,z,q)
                        events+=1;strict+=q.numerator*fact(m)<good*q.denominator
                        improved+=q>z
                        if X in(1,M-1)or m<=3:
                            a,j=interval(C,X,t,h,True)
                            assert a==q and good*j.denominator<=j.numerator*fact(m)
                            assert j<=min_exposure(s,X.bit_count(),t,h)
                            steps+=1
                    # Exact probability of selecting no marks for a flat Y.
                    if t<=d and v==X.bit_count():
                        x,q=limits(v,l,u,d,t,1,tuple(ranks[t]))
                        assert q.numerator*fact(m)==(fact(m)-b[0])*q.denominator
                        sharp+=1
            # Check every monomial of the rank-only upper example.
            for e in range(s+1):
                X=(1<<e)-1
                if C!=[1<<i for i in range(s)]+[0]*(m-s):break
                for t,Q in enumerate(S):
                    for h in range(t+1):
                        prob=Fraction(sum(c for z,c in Q.items()if (X&~z).bit_count()>=h),fact(m))
                        assert prob==min_exposure(s,e,t,h)
                        powers+=1
    print(m,count,events,strict,improved,sharp,steps,powers,flush=True)
if __name__=="__main__":
    for m in range(7):run(m,'--short'in sys.argv)
    for v in (8,12,16,24,32,48):
        for a in (5,10,50):
            s=192
            t=safe_count(s,v,4,Fraction(a,100))
            assert min_exposure(s,v,t,5)<=Fraction(a,100)
            assert t==s or min_exposure(s,v,t+1,5)>Fraction(a,100)
            print(v,a,t,'%.10f'%min_exposure(s,v,t,5),'%.10f'%min_exposure(s,v,t+1,5))

