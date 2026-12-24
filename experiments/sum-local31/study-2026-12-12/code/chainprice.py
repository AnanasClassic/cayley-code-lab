"""Exact prices of sequential removal of degree-ordered batches in Ferrers diagrams."""
from bisect import bisect_right
from itertools import combinations_with_replacement
from functools import lru_cache
import random,sys
def inv(rows):
    # rows sorted by nonincreasing degree, (class size, degree)
    u=0;r=[]
    for i,(sz,d)in enumerate(rows):
        v=rows[i+1][1]if i+1<len(rows)else 0
        assert sz>0 and d>=v and d>0
        u+=sz
        if d>v:r.append((d-v,u))
    return r[::-1]
class Diagram:
    def __init__(self,rows,C):
        self.C=C
        self.length=sum(a for a,d in rows)
        self.starts=[];self.volume=[];self.degree=[]
        offset=charge=0
        for a,d in rows:
            start=(offset+C-1)//C
            offset+=a
            t=(offset+C-1)//C
            if t==start:continue
            self.starts.append(start);self.volume.append(charge)
            self.degree.append(d)
            charge+=d*(t-start)
        self.price=charge+self.length
    def cell(self,i):
        k=bisect_right(self.starts,i)-1
        assert k>=0 and 0<=i*self.C<self.length
        d=self.degree[k]
        return d,self.volume[k]+(i-self.starts[k]+1)*d-self.degree[0]
    def plan(self,Y):
        C=self.C
        for i in self.starts:
            d,x=self.cell(i)
            j=(d-1)//C
            e,y=Y.cell(j)
            assert e>i*C
            yield self.length+Y.length+x+y-C*i*j,i,j
def design(rows,C):
    if not rows:return (0,0,0,0,0)
    X,Y=Diagram(rows,C),Diagram(inv(rows),C)
    value,i,j,first=min((value,i,j,s)for s,(U,V)in enumerate(((X,Y),(Y,X)))for value,i,j in U.plan(V))
    assert value<=min(X.price,Y.price)
    return value,i,j,first,min(X.price,Y.price)
def rec(a,C):
    @lru_cache(None)
    def score(i,j):
        n=max(a[i]-j,0)if i<len(a)else 0
        m=sum(d>j for d in a)-i
        if not n:return 0
        assert m>0
        return min(min(k,m)+n+score(i+k,j)if side==0 else min(k,n)+m+score(i,j+k)
                   for k in range(1,C+1)for side in range(2))
    return score(0,0)
def exercise(a,C):
    rows=[(1,d) for d in a]
    v,i,j,s,w=design(rows,C)
    assert v==rec(a,C),(a,C,v,rec(a,C))
    assert v>=len(a)+a[0] and v*C>=sum(a) and w<=2*v
    p=0
    x=list(a)
    for k,turn in ((i,s),(j,1)):
        if turn:x=[sum(d>b for d in x)for b in range(x[0])]
        for t in range(k):
            assert len(x)>C
            p+=C+x[0];x=x[C:]
    assert min(len(x),x[0])<=C
    assert v==p+len(x)+x[0]
    return v,w
if __name__=='__main__':
    count=imp=0;best=(1.,None)
    def check(a,C):
        global count,imp,best
        v,w=exercise(a,C)
        count+=1;imp+=v<w
        if w/v>best[0]:best=w/v,(a,C,v,w)
    for m in range(1,9):
        for a in combinations_with_replacement(range(1,9),m):
            for C in range(1,min(m,a[-1])+1):check(a[::-1],C)
    print('up to 8 by 8',count,imp,best)
    rng=random.Random(801235)
    for j in range(400):
        m,n=rng.randint(10,65),rng.randint(10,64)
        a=tuple(sorted([rng.randint(1,n)for _ in range(m)],reverse=True))
        check(a,rng.randint(1,10))
    print('all',count,imp,best)
