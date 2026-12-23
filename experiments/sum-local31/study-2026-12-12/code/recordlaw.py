"""Exact integer checks of pooled loads, graph ranks, and priority rules.
Run with standard Python 3.10+ without -O. No experiment data are required.
"""
from collections import Counter
from itertools import product,combinations
from math import comb
from fractions import Fraction as Fr
from functools import lru_cache

def rank(items):
    piv={}
    for x in items:
        while x:
            t=x.bit_length()-1
            if t not in piv:piv[t]=x;break
            x^=piv[t]
    return len(piv)

def code(x,cols):
    y=0
    for j,c in enumerate(cols):
        if (x>>j)&1:y^=c
    return y

def grank(active,n):
    adj=[[]for _ in range(n)]
    for x,y in active:adj[x].append(y);adj[y].append(x)
    color=[None]*n;odd=False;c=0
    for root in range(n):
        if color[root]!=None:continue
        color[root]=0;c+=1;todo=[root]
        while todo:
            x=todo.pop()
            for y in adj[x]:
                if color[y]==None:color[y]=color[x]^1;todo.append(y)
                elif color[y]==color[x]:odd=True
    return n-c+odd

def graphs(last=6):
    total=0
    for n in range(2,last+1):
        edges=list(combinations(range(n),2))
        for mask in range(1<<len(edges)):
            active=[e for i,e in enumerate(edges)if mask>>i&1]
            L=[((1<<x)|(1<<y))>>1 for x,y in active]
            assert grank(active,n)==rank(2*u+1 for u in L)
            ways=Counter(a^b for a,b in product(L,repeat=2))
            energy=sum(v*v for v in ways.values())
            m=len(L)
            assert energy<=min(m**3,3*m*m-2*m+24*comb(m,2))
            total+=1
    print('graph subsets through',last,'vertices',total)

def all_loads(d,h):
    """Check all subsets by a subset transform. Counts include empty buckets."""
    B=1<<h
    labels=range(1,1<<d);size=1<<len(labels)
    masks=Counter()
    for c in product(range(B),repeat=d):
        ma=[0]*B
        for u in labels:ma[code(u,c)]|=1<<(u-1)
        masks.update(ma)
    assert sum(masks.values())==B**(d+1)
    # A[m][j] counts (map,auxiliary address) pairs making all labels in
    # a j-element subset of mask m hit that address, summed over these subsets.
    A=[]
    for mask in range(size):
        k=mask.bit_count()
        r=rank(2*u+1 for u in labels if mask>>(u-1)&1)
        A.append([0]*k+[B**(d+1-r)])
    for i in range(len(labels)):
        for mask in range(size):
            if mask>>i&1:
                a=A[mask]
                for j,z in enumerate(A[mask^(1<<i)]):a[j]+=z
    totals=B**(d+1)
    nc=0
    for mask,poly in enumerate(A):
        out=[0]*len(poly)
        for ma,v in masks.items():out[(mask&ma).bit_count()]+=v
        for t,val in enumerate(poly):
            assert val==sum(z*comb(j,t)for j,z in enumerate(out)),(mask,poly,out)
        m=mask.bit_count()
        if m==0:continue
        for K in range(1,m+1):
            t=sum(min(i,K)*z for i,z in enumerate(out))
            gap=(m+B*K)*totals-2*B*t
            assert gap>=0 and gap**2<=totals**2*((m-B*K)**2+m*(B-1))
            nc+=1
        L=[u for u in labels if mask>>(u-1)&1]
        cnt=Counter(a^b for a,b in product(L,repeat=2))
        e=sum(x*x for x in cnt.values())
        fourth=sum(z*(j*B-m)**4 for j,z in enumerate(out))
        assert fourth==totals*(B-1)*(e+3*m*m*(B-2)+m*(B-2)*(B-4))
        if m%B==0:
            K=m//B
            deficit=sum(z*max(0,K-j)for j,z in enumerate(out))
            assert 4*deficit**2*fourth*B**2 >= (totals*m*(B-1))**3
            if e==m**3:
                assert deficit*(2*B)<=totals*(B-1)
    print('label dimension',d,'h',h,'nonempty libraries',size-1,'capacity checks',nc)
    return nc

def pooled(k,B,S,K):
    """Return exact numerator, denominator of E T, by the rank formula."""
    coeff=[0]*(len(S)+1)
    for t in range(len(S)+1):
        for sub in combinations(S,t):
            power=B**(k+1-rank(2*x+1 for x in sub))
            for j in range(t+1):coeff[j]+=power*comb(t,j)*(-1)**(t-j)
    return sum(min(j,K)*v for j,v in enumerate(coeff)),B**k

def smallpairs():
    # left and right libraries with linear relations; left costs have ties.
    configurations=0
    for dims,r,h,p in ((3,2,1,1),(2,3,1,1),(2,3,2,1)):
        B=1<<h;A=1<<r
        for L0,R0 in ((range(1,1<<dims),range(1,4)),(range(2,1<<dims),[1,3])):
            def cost(u):return u.bit_count()+((u&3).bit_count()%2)*2
            L=sorted(L0,key=cost);R=sorted(R0,key=cost)
            for K in (1,2):
                ET=[0]+[Fr(*pooled(dims,B,L[:i],K))for i in range(1,len(L)+1)]
                for P in ([1,2]if h==1 else[1,2,3]):
                    offs=sorted(range(B),key=int.bit_count)[:P]
                    for tau in (0,1):
                        count=Counter()
                        for l in product(range(A),repeat=dims):
                            buckets=[[]for _ in range(B)]
                            for j,u in enumerate(L,1):
                                x=code(u,l)
                                if len(buckets[x%B])<K:buckets[x%B].append((cost(u),x,j))
                            for rr in product(range(A),repeat=2):
                                for j,v in enumerate(R,1):
                                    y=code(v,rr)
                                    for a in offs:
                                        for price,x,i in buckets[(y%B)^a]:
                                            z=x^y
                                            if ((z>>h)&((1<<p)-1)).bit_count()<=tau:
                                                count[i,j,price+cost(v)+z.bit_count()]+=1
                        # Independently integrate the pass probability against
                        # the incremental occupancy of each prefix.
                        for i,u in enumerate(L,1):
                            for j,v in enumerate(R,1):
                                for w in range(0,r+cost(v)+cost(u)+1):
                                    pass_count=sum((a%B in offs and ((a>>h)&((1<<p)-1)).bit_count()<=tau and a.bit_count()+cost(u)+cost(v)==w)for a in range(A))
                                    assert count[i,j,w]==(ET[i]-ET[i-1])*pass_count*A**(dims+1)
                                    configurations+=1
    print('priority identities by record and weight',configurations)

def main():
    if not __debug__:raise SystemExit('Do not disable assertions.')
    graphs()
    nc=sum(all_loads(k,h)for k,h in ((2,1),(2,2),(2,3),(3,1),(3,2),(3,3),(4,1),(4,2)))
    smallpairs()
    print('verified',nc,'capacity cases')
if __name__=='__main__':main()
