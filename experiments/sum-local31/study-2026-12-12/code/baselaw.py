"""Exact derivatives with and without conditioning on a binary matroid basis."""
from itertools import combinations
from fractions import Fraction as F
import random,json,sys
from pathlib import Path
from math import comb
from potential import variation
from recognize import parse,serialize,rref
from word import generators
from regular import graph
from collections import Counter
def compare(data,first=False):
    n,h=parse(data)
    L=h[0].bit_count();J=len(h)*L//n
    assert all(x.bit_count()==L for x in h)
    B=rref(h);r=len(B)
    S=[v for _,v in generators(n,B)]
    k=n-r
    if k>16:return
    q=0;d=n;words=[]
    for i in range(1,2**k):
        q^=S[(i&-i).bit_length()-1]
        w=q.bit_count()
        if w<d:d=w;words.clear()
        if w==d:words.append(q)
    if d>n-2 or d<2 or not words:return
    # Bi is basis of H iff the complementary columns are independent
    # for the systematic generator of the null space.
    vec=[sum(((x>>j)&1)<<i for i,x in enumerate(S))for j in range(n)]
    def val(x):return sum(comb((u&x).bit_count(),2)for u in h)
    pairs=[]
    for x in words:
        for p in (1,2,3,4):
            a=d-p
            if a<0 or a>r or r-a>n-d:continue
            u=variation(n,J,L,r,d,a,val(x))
            if u>0:pairs.append((x,p,u))
    if not pairs:return
    qf=[(1<<n)-1]
    pivots=[0]*k
    def bases(i,count,sup):
        if not count:
            yield qf[0]^sup
        else:
            for j in range(i,n-count+1):
                u=vec[j]
                while u:
                    a=u.bit_length()-1
                    if pivots[a]:u^=pivots[a]
                    else:
                        pivots[a]=u
                        yield from bases(j+1,count-1,sup|(1<<j))
                        pivots[a]=0;break
    allb=[(x,val(x))for x in bases(0,k,0)]
    ne=len(allb);su=sum(t for b,t in allb)
    for x,p,v in sorted(pairs,key=lambda y:(y[1],y[0])):
        a=d-p
        g=[t for b,t in allb if (x&b).bit_count()==a]
        if not g:continue
        real=F(sum(g),len(g))-F(su,ne)
        rec=dict(n=n,k=k,r=r,J=J,L=L,w=d,multiplicity=len(words),p=p,a=a,
              support=[j+1 for j in range(n)if x>>j&1],phi=val(x),subsets=str(v),conditional=str(real),
              bases=ne,event=len(g),sum_phi_all=su,sum_phi_event=sum(g),rows=serialize(n,h).splitlines())
        if real<0 or first:yield rec
def examples():
    yield from []
    for J,L,z in [(3,4,5),(3,5,5),(3,3,5),(3,3,6),(3,4,6),(2,3,6),(2,4,5),(2,5,5),(2,3,5),(2,6,6),(3,3,7)]:
        if L*z>25:continue
        for t in range(16):
            try:q=graph(J,L,z,'QC' if not t else 'layered',89752+t)
            except ValueError:continue
            yield q.decode()
def main():
    for i,a in enumerate(examples()):
        for record in compare(a):
            p=Path('tables/base-counterexample.json')
            p.write_text(json.dumps(record,indent=2)+'\n')
            print(i,[(k,v)for k,v in record.items()if k!='rows'],flush=True)
            return
        if i%10==0:print('checked',i,flush=True)
if __name__=="__main__":main()
