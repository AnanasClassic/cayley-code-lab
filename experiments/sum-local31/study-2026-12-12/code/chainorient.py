from chaintry import peel,transpose
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
def relax(a,C):
    m=len(a);n=a[0]
    pairs=[(i,j)for i,d in enumerate(a)for j in range(d)]
    T=len(pairs);v=m+n
    # orientation 0 => store row, stream column. 1 => store column, stream row
    # first v = store, second v = stream
    N=T+2*v
    A=np.zeros((v+2*T,N));b=np.zeros(v+2*T)
    for k,(i,j)in enumerate(pairs):
        j+=m
        A[i,2*v+k]=1;A[j,2*v+k]=-1;b[j]-=1
        A[v+2*k,i]=A[v+2*k,2*v+k]=-1;b[v+2*k]=-1
        A[v+2*k+1,j]=-1;A[v+2*k+1,2*v+k]=1
    for i in range(v):A[i,v+i]=-C
    u=np.ones(N);u[v:2*v]=np.ceil(np.array(a+transpose(a))/C)
    c=np.zeros(N);c[:2*v]=1
    g=np.zeros(N);g[:2*v]=1
    p=milp(c,integrality=g,constraints=LinearConstraint(A,-np.inf,b),bounds=Bounds(0,u),options={'mip_rel_gap':0})
    assert p.success
    return round(p.fun),p.x[:2*v],p.x[2*v:]
if __name__=='__main__':
    from random import Random
    rng=Random(344124701)
    for z in range(500):
        n=rng.randrange(3,12);m=rng.randrange(3,12);C=rng.randrange(2,min(m,n))
        a=tuple(sorted([n]+[rng.randint(1,n)for _ in range(m-1)],reverse=True))
        u,S,L=relax(a,C);v=peel(a,C)
        if u!=v:print(z,a,C,u,v,S,L,flush=True);break
        if not (z+1)%25:print(z+1,flush=True)
