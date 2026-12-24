"""Exact lower certificate for *arbitrary ordered* two-list covers.
Not an assumption of prefix/suffix closure. All computations use Python integers.
"""
from math import comb
from itertools import accumulate
from bisect import bisect_right,bisect_left
from functools import lru_cache
import csv,sys
from cutlib import exact
def instance(m,t,j,alpha=1,beta=1):
    M=m-t;h=t-j
    L=[alpha*comb(i+j-1,j-1)for i in range(M+1)]
    R=[beta*comb(i+h-1,h-1)for i in range(M+1)]
    P=list(accumulate(L));Q=list(accumulate(R))
    # A path has one split. Classes use reversed gaps on the suffix side.
    L=L[:sum(a<=b for a,b in zip(L,reversed(Q))) if j>1 else M+1]
    R=R[:sum(a<b for a,b in zip(R,reversed(P))) if h>1 else M+1]
    return L,R
def check(m,t,j,L,R):
    """Maximum violation of the capacitated Hall inequalities over two terminal segments.
    Positive means no lower certificate of this special type."""
    M=m-t;h=t-j
    P=[0,*accumulate(L)];Q=[0,*accumulate(R)]
    if not L or not R:return P[-1]+Q[-1],(0,0)
    if t==2:return 0,(len(L),len(R))
    def cross(i,k):
        # capacity of one row restricted to first k columns
        k=min(k,M-i+1)
        if j==1:return L[i]*k
        if h==1:return Q[k]
        b=bisect_left(R,L[i],0,k)
        return Q[b]+(k-b)*L[i]
    def grow(x,y):
        if x+y>M:return 0
        return L[x]if j==1 else R[y]if h==1 else min(L[x],R[y])
    # At fixed terminal rows starting at x, choose terminal columns.
    # Include column y iff R[y] > sum_{i<x} cap(i,y). The ratio of this
    # right-hand side to R[y] is non-increasing as y increases.
    # Evaluate all pairs here for an independent transparent check.
    total=P[-1]+Q[-1]-sum(cross(i,len(R))for i in range(len(L)))
    best=total;where=(0,0);rect=[0]*(len(R)+1)
    for x in range(1,len(L)+1):
        q=0
        for y in range(1,len(R)+1):
            q+=grow(x-1,y-1);rect[y]+=q
            value=total-P[x]-Q[y]+rect[y]
            if value>best:best=value;where=(x,y)
    assert total+rect[-1]==P[-1]+Q[-1]
    return best,where
def slope(m,t,j,L,R):
    """Same maximum violation, near-linear in m via cumulative sums and binary search."""
    M=m-t;h=t-j
    P=[0,*accumulate(L)];Q=[0,*accumulate(R)]
    if not L or not R:return P[-1]+Q[-1]
    if t==2:return 0
    # For fixed x, adding unchosen columns y gives increment sum of
    # capacities from i<x minus R_y. Sum of min terms reaches R_y iff
    # sum of unconstrained L_i does, except the special endpoint capacities.
    def horizon(x):
        if j==1:return min(len(R),bisect_right(R,P[x]),M+2-x)
        if h==1:return len(R)if x else 0
        return min(len(R),bisect_right(R,P[x]))
    def row(i,c):
        c=min(c,M+1-i)
        if j==1:return c*L[i]
        if h==1:return Q[c]
        y=bisect_left(R,L[i],0,c)
        return Q[y]+(c-y)*L[i]
    def col(k,c):
        c=min(c,M+1-k)
        if j==1:return P[c]
        if h==1:return c*R[k]
        x=bisect_left(L,R[k],0,c)
        return P[x]+(c-x)*R[k]
    # Use monotonicity of the optimal column boundary even at j=1,
    # checking the endpoint via the actual column sum.
    tot=P[-1]+Q[-1];value=0;best=0;last=0
    for i in range(len(L)):
        tot-=row(i,len(R))
        value+=row(i,last)-L[i]
        while last<len(R):
            gain=col(last,i+1)-R[last]
            if gain<0:break
            value+=gain;last+=1
        best=max(best,value)
    return tot+best
def certify(m,t,a=1,b=1,slow=False):
    pairs=records=0;maxdeficit=0;failed=[]
    for j in range(1,t):
        L,R=instance(m,t,j,a,b)
        d=slope(m,t,j,L,R)
        if slow:assert d==check(m,t,j,L,R)[0],(m,t,j,d,check(m,t,j,L,R))
        assert d>=0
        if d>0:failed.append((j,d));maxdeficit+=d
        pairs+=len(L)*len(R)
        records+=sum(L)+sum(R)
    if a==b==1 and slow:
        assert exact(m,t)[1]==records
    return records,maxdeficit,failed
def run(maxm=70):
    totals=[0,0,0]
    vals=[]
    for m in range(2,maxm+1):
        for t in range(2,m+1):
            vol,d,failed=certify(m,t,slow=m<=20)
            vals.append((m,t,vol,d,' '.join(str(j)for j,_ in failed)))
            totals[0]+=1;totals[1]+=int(not d);totals[2]+=int(bool(d)and 2*t<=m)
            if d and 2*t<=m and totals[2]<=10:print('sparse failure',m,t,failed[:5],flush=True)
    with open('tables/cutdual-'+str(maxm)+'.csv','w',newline='')as f:
        z=csv.writer(f);z.writerow('m t volume shortfall failed'.split());z.writerows(vals)
    print('total, proved, low-rate failures',totals)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 64)
