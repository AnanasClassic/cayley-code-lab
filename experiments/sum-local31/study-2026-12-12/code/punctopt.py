import math, numpy as np
from scipy.optimize import brentq,minimize
log=math.log2
def entropy(u):return -u*log(u)-(1-u)*log(1-u)
def solve(p,c,b,l):
    D=1<<(p-1)
    x=2.**(l*c);t=x**D;Z=t+D*x+(D-1)
    h4=log(Z) - ((t/Z)*D + D*x/Z)*log(x)
    a=(b**p-1)*x/(D*x+D-1)
    f=(D*x+D-1)/Z*b**p/(b**p-1)
    P=1./(1.+2.**l)
    d=P*b/(b-1.)
    h1=entropy(P); R=h4-p*f
    if d>1.00000000001 or d<=h1 or R<=0 or a>b-1.+1.e-13 or a>(b/2)**(p-2)+1e-13 or a<=(b/2)**(p-1):return -1,None
    L=R/(d-h1)
    if L>1e6:return -1,None
    r=h4+L*h1
    def alt(y):
        a1=(y/2)**(p-1);b1=(y**p-1-y**(p-1))/(D-1)
        if b1<=0:return None
        f1=y**p/(Z*b1)
        m1=D*x/Z-f1/y
        d1=min(P*y/(y-1),1.)
        s=p*f1+(p-1)*m1+L*d1-r
        return s,a1,b1,f1,m1,d1
    left=max(1.619 if p==4 else 1.45,b-.1)
    test=alt(left)
    if test is None or test[0]<0 or alt(b)[0]>=0:return -1,None
    y=brentq(lambda z:alt(z)[0],left,b)
    _,a1,b1,f1,m1,d1=alt(y)
    if m1<=0 or f1+m1>1 or a1<b1 or a1>y-1:return -1,None
    def gx(y,d,a,q):
        return r*(1-log(y))+(D*x*log(a)+(D-1)*log(q))/Z+L*(P*log(y-1)if d<1. else log(y)-h1)
    n=c*(2*D-2)+L; k=p+L-r
    E0=gx(b,d,a,a/x);E1=gx(y,d1,a1,b1)
    return (E0-E1)/n,dict(p=p,c=c,l=l,b=b,a=a,lift=x,y=y,L=L,k=k,n=n,f=f,d=d,f1=f1,m1=m1,d1=d1,E0=E0/n,E1=E1/n,w=c*D*(D-1)*(x+1)/Z+L*P)
if __name__=="__main__":
    for p in (4,5,6):
        best=(-1,None)
        for c in range(1,8):
            cur=(-1,None)
            for b in np.linspace(1.49,1.98,491):
                for al in np.linspace(0.,.5,50):
                    l=-log(b-1)+al
                    z=solve(p,c,b,l)
                    if z[0]>cur[0]:cur=z
            if cur[0]>0:print(p,c,round(cur[0]*1.e6,5),cur[1]['l'],cur[1]['b'])
            if cur[0]>best[0]:best=cur
        print(best)
