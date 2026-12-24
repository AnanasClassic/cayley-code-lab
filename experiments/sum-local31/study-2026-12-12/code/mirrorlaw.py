"""Two complementary tails for an omitted row or a pair.
Condition on the omitted rows, addressing mask and signature coordinates.
The remaining binary generator entries are iid. All quantities are exact.
"""
from itertools import product,combinations
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from blendmean import loads,expected,masks,C
@lru_cache(maxsize=20000)
def common(n,t,R,S):
    assert 0<=t<=n
    return sum(comb(t,i)*sum(comb(n-t,j)for j in range(1+min(n-t,R-i,S-t+i)))for i in range(t+1))
def overlap(r,h,p,tau,P,cost,w,delta,x,y):
    # delta = distance in the unobserved part of the two translations.
    n=r-h-p
    total=0
    for z in masks(h,P,'ball'):
        for s in range(tau+1):
            bound=w-cost-z.bit_count()-s
            total+=comb(p,s)*common(n,delta,bound-x,bound-y)
    return Q(total,1<<r)
def joint(r,L,R,h,K,P,p,t,u,w,num=1,delta=0):
    assert num in (0,1,2) and u+t<p
    base=expected(r,L,R,h,K,P,t,w,p)
    high=expected(r,L,R,h,K,P,u,w-1,p) if num else 0
    joint=base+num*high
    if num<2:return joint,joint
    joint+=expected(r,L,R,h,K,P,t,w-2,p)
    drop=0
    T,U=loads(L,h,K)
    for a,v in [(1,U),(2,T-U)]:
        for b,z in [(1,R-1),(2,comb(R-1,2))]:
            lowlow=overlap(r,h,p,t,P,a+b,w,delta,0,2)
            highhigh=overlap(r,h,p,u,P,a+b,w,delta,1,1)
            drop+=v*z*(lowlow+highhigh)
    return joint,joint-drop
def exact(L,R,r,h,K,P,p,t,u,x1,x2):
    # Enumerate residuals of the remaining labels, and use both anchor translates.
    k=L+R-2
    assert (x1&((1<<(h+p))-1))==(x2&((1<<(h+p))-1))==(((1<<p)-1)<<h)
    d=(x1^x2).bit_count()
    def edges(ss):return [1<<i for i in ss]+[(1<<i)|(1<<j)for i,j in combinations(ss,2)]
    X=edges(range(L-1));Y=edges(range(L-1,k));Z=masks(h,P,'ball')
    length=r+7
    each=[0]*length;together=[0]*length;some=[0]*length;n=0
    for A in product(range(1<<r),repeat=k):
        images=[0]
        for j in A:images+=[v^j for v in images]
        groups=[[]for _ in range(1<<h)]
        for x in X:
            b=groups[images[x]%(1<<h)]
            if len(b)<K:b.append(x)
        minimum=length
        for y in Y:
            for offset in Z:
                for x in groups[offset^images[y]%(1<<h)]:
                    v=images[x^y];best=length
                    for i,s in enumerate([0,x1,x2,x1^x2]):
                        j=v^s
                        if (j%(1<<h))not in Z or ((j>>h)%(1<<p)).bit_count()>(u if i==1 or i==2 else t):continue
                        c=(x^y).bit_count()+i.bit_count()+j.bit_count()
                        each[c]+=1;best=min(best,c)
                    if best<length:together[best]+=1;minimum=min(best,minimum)
        if minimum<length:some[minimum]+=1
        n+=1
    for w in range(length):
        m,j=joint(r,L,R,h,K,P,p,t,u,w,2,d)
        assert Q(sum(each[:w+1]),n)==m and Q(sum(together[:w+1]),n)==j
        f=Q(sum(some[:w+1]),n)
        _,g=joint(r,L,R,h,comb(L,2),P,p,t,u,w,2,d)
        assert j-g*g/2<=f<=j
    print('translations',n,L,R,r,h,K,P,p,t,u,d,flush=True)
    return n
def main():
    m=sum([exact(3,3,4,1,1,1,2,1,0,6,14),exact(3,3,4,2,2,3,1,0,0,4,4),
           exact(4,4,3,1,1,2,1,0,0,2,6),exact(3,2,5,2,2,2,2,0,1,12,28)])
    print('total',m)
    for w in (40,44,48,50,54,60):
        a,b=[joint(200,100,100,7,32,1,64,19,18,w,j)[0]for j in (0,1)]
        c,d=joint(200,100,100,7,32,1,64,19,18,w,2,92)
        print('prediction',w,float(a),float(b/a),float(c/a),float(d/a),flush=True)
if __name__=="__main__":main()
