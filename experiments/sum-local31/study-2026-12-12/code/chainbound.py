from chaintry import peel,transpose
from random import Random
def simple(a,C):
    b=transpose(a);m=len(a)
    best=10**12
    for s in range(1<<m):
        q=sum(((d-1)//C)*C for i,d in enumerate(a)if not(s>>i&1))
        cost=q+sum(min((d-1)//C*C,(s&((1<<d)-1)).bit_count())for d in b)
        if cost<best:best=cost;bestS=s;cost0=q
    return (best+C-1)//C+m+len(b),bestS,cost0
def perm(a,C):
    b=transpose(a)
    f,g=0,0
    best=10**12
    for r in range(len(a)+1):
        for s in range(len(b)+1):
            q=sum(((d-1)//C)*C for d in a[r:])+sum(((d-1)//C)*C for d in b[s:])
            q+=sum(min(s,j)for j in a[:r])
            if q<best:best=q;f,g=r,s
    return (best+C-1)//C+len(a)+len(b),f,g
if __name__=='__main__':
    rng=Random(353435132)
    for i in range(1000):
        m=rng.randint(3,10);n=rng.randint(3,18);C=rng.randint(2,min(m,n)-1)
        a=tuple(sorted([n]+[rng.randint(1,n)for _ in range(m-1)],reverse=True))
        x,s,q=simple(a,C); v=peel(a,C)
        if x<v:
            print(i,a,C,v,x,bin(s),q,perm(a,C))
            if i>=90:break
    else:print('okay')
def stored(a,C):
    b=transpose(a)
    k=sum(a);m=len(a);n=len(b)
    def rem(x):return (x-1)%C+1
    v=min((k-sum(map(rem,a[i:]))-sum(map(rem,b[d:])),i,d)for i,d in enumerate((*a,0)))
    return (v[0]+C-1)//C+m+n,v
def stress():
    rng=Random(353435132)
    fails=0
    for i in range(100000):
        m=rng.randint(3,19);n=rng.randint(3,19);C=rng.randint(2,min(m,n)-1)
        a=tuple(sorted([n]+[rng.randint(1,n)for _ in range(m-1)],reverse=True))
        x,s=stored(a,C); v=peel(a,C)
        if x<v:
            print(i,a,C,v,x,s,perm(a,C));fails+=1
            if fails>=7:break
    else:print('okay')
