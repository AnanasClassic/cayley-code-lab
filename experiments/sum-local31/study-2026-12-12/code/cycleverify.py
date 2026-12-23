"""Independent arithmetic for intervals, residual weight and shifted quotas."""
from functools import lru_cache
from math import gcd,comb
from imageaudit import cycle
def pathproof(info,v):
    n,h,g,col=info;z,d=v['ballot'];W=v['w']
    assert z>=3 and n%z==0 and 1<=d<z and gcd(z,d)==1
    assert len(v['sets'])==1 and 'image'not in v and 'orbit'not in v
    ell=n//z;q,s,ev,u=v['sets'][0];b=v['b']
    assert b==(len(u)+ell-1)//ell and q*z>b*W
    for row in g:
        y=sum(1<<cycle(j,z,d)for j in range(n)if row>>j&1)
        assert not any((y&mask).bit_count()%2 for mask in h)
    off={}
    for i in range(0,len(u),ell):
        used=set()
        for j in u[i:i+ell]:
            a,c=divmod(j-1,z)
            assert a not in used
            if i==0:off[a]=c
            assert c==(off[a]+d*(i//ell))%z
            used.add(a)
    return z
def limits(m,t,bounds):
    a=list(range(t));b=list(range(m-t,m))
    ok=True
    for k,L,U in bounds:
        if L>t or U<0:ok=False;continue
        if L>0:b[L-1]=min(b[L-1],k-1)
        if U<t:a[U]=max(a[U],k)
    for i in range(1,t):a[i]=max(a[i],a[i-1]+1)
    for i in range(t-2,-1,-1):b[i]=min(b[i],b[i+1]-1)
    return ok and all(i<=j for i,j in zip(a,b)),tuple(a),tuple(b)
def details(v,levels,j,t,idx,rule,n):
    W=v['w'];_,s,ev,u=v['sets'][j];m=len(u)
    ii,jj,num,fraction,*z=v['band'][str(idx)]
    assert len(z)==2*t
    constraints=[];perm=u[:]
    if v['special']==5:
        assert ii==jj==-1 and rule in (1,2,3,4,5,6,7)
        period,_=v['ballot'];ell=n//period
        constraints=[(min(m,h*ell),0,h*W//period)for h in range(1,v['b']+1)]
        if rule in (3,7) and (not t or z==[v for i in range(t) for v in (i,i+m-t)]):constraints=[]
    else:
        assert rule in (1,2,3,4) and 0<=v['special']<=3
        assert (ii==-1 and jj==-1)or (ii!=j and jj!=j and ii!=jj)
        A,B=[set(v['sets'][h][3])&set(u) if h>=0 else set() for h in (ii,jj)]
        perm=sorted(u,key=lambda x:(x in B)-(x in A))
        assert set(perm[:len(A)])==A and set(perm[m-len(B):])==B
        if ii>=0:constraints.append((len(A),max(0,t+levels[ii]-W),t))
        if jj>=0:constraints.append((m-len(B),0,min(t,W-levels[jj])))
        if rule in (2,4):constraints=[]
    ok,a,b=limits(m,t,constraints)
    assert z==[q for r in zip(a,b) for q in r],(constraints,z,a,b,v['special'],t)
    return perm,ok,a,b,num,fraction
@lru_cache(maxsize=24000)
def arith(m,t,ok,a,b):
    if not ok:return 0,(0,0,0)
    if t<2:return (b[0]-a[0]+1 if t else 1),(0,0,0)
    def forward(a,b):
        states=[]
        for i in range(len(a)):
            row=[0]*m;k=0;z=1 if i==0 else 0
            for x in range(a[i],b[i]+1):
                if i:
                    while k<x:z+=states[-1][k];k+=1
                row[x]=z
            states.append(row)
        return states
    A=forward(a,b);B=[r[::-1]for r in forward([m-1-u for u in b[::-1]],[m-1-u for u in a[::-1]])[::-1]]
    L=[];R=[];mass=[]
    for i in range(t):
        values=[x for x in range(a[i],b[i]+1)if i==0 or i<t-8 or (i<t-1 and i<8 and A[i][x]<=B[i][x])]
        assert values==list(range(a[i],a[i]+len(values)))
        L.append(sum(A[i][x]for x in values));R.append(sum(B[i])-sum(B[i][x]for x in values))
        mass.append(sum(A[i][x]*B[i][x]for x in values))
    assert mass[0]==sum(A[-1])==sum(B[0]) and mass[-1]==0
    assert all(x>=y for x,y in zip(mass,mass[1:]))
    v=[sorted((x,y))for x,y in zip(L,R[1:])if x and y]
    return mass[0],(sum(x for x,y in v),sum(y for x,y in v),max(x for x,y in v))
def check(v,levels,j,t,idx,rule,n):
    perm,ok,a,b,num,fraction=details(v,levels,j,t,idx,rule,n)
    m=len(perm);pairs,counts=arith(m,t,ok,a,b)
    assert min(4000000000000000000,pairs)==num
    if rule>=6:
        assert v['special']==5 and m==v['sets'][j][1]
        assert v['steps'][idx][8:11]==[0,pairs,pairs]
        return (0,0,0)
    if rule in (1,3) and v['special']!=5:assert abs(pairs/comb(m,t)-fraction)<1e-8
    return counts
