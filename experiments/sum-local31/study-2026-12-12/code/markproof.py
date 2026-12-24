"""Independent exact rational witnesses for the ordered-volume lower bound.
The small audit materializes every marked tuple and checks all record loads,
including records never used in the upper construction. No floating point.
"""
from fractions import Fraction
from collections import defaultdict
from math import comb
from itertools import combinations
import csv,sys
from pathlib import Path
from cutlib import exact
def allocation(m,t,j):
    M=m-t;h=t-j
    assert m>=2*t and 1<=j<t
    A=[comb(j-1+x,x)for x in range(M+1)]
    B=[comb(h-1+x,x)for x in range(M+1)]
    I={i for i in range(M+1)if j==1 or A[i]<=comb(h+M-i,h)}
    W={w for w in range(M+1)if h==1 or B[w]<comb(j+M-w,j)}
    assert all(i in I for i in range(h+1)) and all(w in W for w in range(j+1))
    # Scale the single fractional rectangle by the smaller corner entry.
    L=defaultdict(int);R=defaultdict(int);D=min(A[h],B[j])
    if A[h]>=B[j]:
        for w in range(j):L[h,w]=B[w]*D
        R[h,j]=B[j]*D
        for i in range(h):
            L[i,j]=A[i]*D
            for w in range(j):R[i,w]=A[i]*B[w]
    else:
        for i in range(h):R[i,j]=A[i]*D
        L[h,j]=A[h]*D
        for w in range(j):
            R[h,w]=B[w]*D
            for i in range(h):L[i,w]=A[i]*B[w]
    for i in sorted(I):
        if i<=h:continue
        row=A[i]
        for w in range(M-i+1):
            x=min(row,B[w])
            assert x>0 and w in W and (i,w)not in L
            L[i,w]=x*D;row-=x
            if not row:break
        assert not row
    for w in sorted(W):
        if w<=j:continue
        col=B[w]
        for i in range(M-w+1):
            x=min(col,A[i])
            assert x>0 and i in I and (i,w)not in R
            R[i,w]=x*D;col-=x
            if not col:break
        assert not col
    T={};X=defaultdict(int);Y=defaultdict(int)
    for i,w in set(L)|set(R):
        x,y=L[i,w],R[i,w]
        assert i in I and w in W and i+w<=M
        assert x>=0 and y>=0 and x+y<=min(A[i],B[w])*D
        T[i,w]=(x,y,D*A[i]*B[w]);X[i]+=x;Y[w]+=y
    assert all(X[i]==D*A[i] for i in I)and all(Y[w]==D*B[w]for w in W)
    return T,(sum(X.values())+sum(Y.values()))//D
def verify(m,t,brute=False):
    M=m-t
    b,formula=exact(m,t)
    reduced=(t>2 and m<2*t)
    if reduced:b[2]=M+1
    allocated={};mass=0
    if m>=2*t:
        for j in range(1,t):
            a,total=allocation(m,t,j)
            mass+=total
            if brute:allocated[j]=a
        assert mass==formula
    if not brute:return mass
    L=set();R=set();loads=defaultdict(Fraction);actual=Fraction(0)
    for S in combinations(range(m),t):
        side=[i-j<b[j+1]for j,i in enumerate(S)]
        assert side[0] and not side[-1]and side==sorted(side,reverse=True)
        j=sum(side)
        L.add(S[:j]);R.add(S[j:])
        if m<2*t:continue
        i=S[j-1]-(j-1);w=M-(S[j]-j)
        x,y,d=allocated[j].get((i,w),(0,0,1))
        for p,v in [(j,x),(j+1,y)]:
            if not v:continue
            z=Fraction(v,d);actual+=z
            for sz in range(p,t+1):loads['prefix',S[:sz]]+=z
            for sz in range(t-p+1,t+1):loads['suffix',S[-sz:]]+=z
    if m>=2*t:
        assert actual==formula and max(loads.values())<=1
        assert all(loads['prefix',a]==1 for a in L)and all(loads['suffix',a]==1 for a in R)
    if reduced:assert len(L)+len(R)<=formula-1
    else:assert len(L)+len(R)==formula
    return len(L)+len(R),len(loads)
def confirm():
    report=[];trials=paths=records=0
    for m in range(2,18):
        for t in range(2,m+1):
            size,num=verify(m,t,True)
            trials+=1;paths+=comb(m,t);records+=num
            report.append((m,t,comb(m,t),exact(m,t)[1],size,num))
    print('exhaustive','cases',trials,'supports',paths,'positive marked record loads',records,flush=True)
    with open('tables/marked-small.csv','w',newline='')as f:
        w=csv.writer(f);w.writerow('m t supports closed constructed positive_loads'.split());w.writerows(report)
    c=0
    with open('tables/marked-wide.csv','w',newline='')as f:
        w=csv.writer(f);w.writerow('m t optimum'.split())
        for m in range(4,145):
            for t in range(2,m//2+1):
                value=verify(m,t)
                w.writerow([m,t,value]);c+=1
        for m,t in [(160,16),(240,16),(320,32),(512,64),(640,64),(1000,100),(1280,128)]:
            value=verify(m,t);w.writerow([m,t,value]);c+=1
    print('large grid verified',c,flush=True)
if __name__=='__main__':confirm()
