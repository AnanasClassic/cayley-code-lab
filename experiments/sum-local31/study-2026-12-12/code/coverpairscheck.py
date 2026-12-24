from coverpairs import *
from random import Random
from itertools import combinations
def partitions(n,q):
    if q==1:yield (n,);return
    for i in range(n+1):
        for v in partitions(n-i,q-1):yield (i,*v)
def literal(w,d,a):
    T=[i for i,n in enumerate(w)for u in range(n)]
    b=len(w).bit_length()-1
    return sum(min(sum((i>>j)&1 for i in case)for j in range(b))>a for case in combinations(T,d))
def check(cap=11):
    P=T=f=grids=0
    for n in range(1,cap+1):
        answers={};shapes={}
        for w in partitions(n,8):
            m=w[1]+w[3]+w[5]+w[7]
            if w[2]+w[3]+w[6]+w[7]!=m or sum(w[4:])!=m:continue
            for d in range(1,n+1):
                for a in range(min(d,m,4)+1):
                    h=miss3(n,d,m,a,w)
                    if n<=8:assert literal(w,d,a)==h;f+=int(n<=8)
                    T+=1
                    if (d,a,m)not in answers or answers[d,a,m]>h:answers[d,a,m]=h
        for (d,a,m),h in answers.items():
            assert optimal3(n,d,m,a)[0]==h
            grids+=1
            prev=None
            for u in range(max(0,2*m-n),m+1):
                v=miss2(n,d,m,a,u)
                if n<=8:assert literal((n-2*m+u,m-u,m-u,u),d,a)==v
                if prev!=None:assert v-prev==delta2(n,d,m,a,u)>=0
                prev=v;P+=1
        print(n,P,T,grids,f,flush=True)
    rng=Random(55087032)
    for it in range(500):
        n=rng.randint(10,72);m=rng.randint(n//3+1,(2*n-1)//3);d=rng.randint(1,min(11,n));a=rng.randrange(5)
        assert counts(n,d,m,a,3)==optimal3(n,d,m,a),(n,d,m,a)
    print('difference grid verified',it+1)
if __name__=="__main__":check()
