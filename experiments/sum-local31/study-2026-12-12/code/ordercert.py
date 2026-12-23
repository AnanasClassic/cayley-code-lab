"""Independent-clock and optimized order exponents. Python 3.10+.
All assertions use outward-rounded intervals. Floats only locate
candidate brackets and do not enter the proof of the inequalities.
"""
from collections import Counter
import math,csv,itertools,argparse
from pathlib import Path
from flatcert import I,Q,log

CASES={
    'bits':[1],
    'triple':[1,2,3],
    'even4':[1,2,4,7],
    'even5':[1,2,4,8,15],
    'even6':[1,2,4,8,16,31],
    'short6':[1,2,3,4,5,6],
    'H7':[1,2,4,8,7,11,13],
    'H8':[1,2,4,8,7,11,13,14],
    'simplex7':list(range(1,8)),
}
def dot(a,b):return (a&b).bit_count()%2
def flats(p,cols):
    V=tuple(range(1<<p));kernels={}
    for mask in range(1<<len(cols)):
        A=tuple(x for x in V if all(not dot(x,v)for j,v in enumerate(cols)if (mask>>j)&1))
        d=len(A).bit_length()-1;assert len(A)==1<<d
        s=sum(any(dot(x,v)for x in A)for v in cols)
        kernels[mask]=A,p-d,s
    return kernels
def affine(p):
    V=frozenset(range(1<<p));spaces={V}
    for c in range(1,1<<p):
        H=frozenset(x for x in V if not dot(x,c))
        spaces|={A&H for A in spaces}
    return {frozenset(x^y for x in A)for A in spaces for y in V}
def sign(h):
    if h.lo>0:return 1
    if h.hi<0:return -1
    return 0
def middle(a,b,f,it=75):
    for _ in range(it):
        x=(a+b)/2
        if f(x)<0:a=x
        else:b=x
    return (a+b)/2
def narrow(x,n=16,bump=8):
    k=round(x*10**n)
    return I(Q(k-bump,10**n),Q(k+bump,10**n))
def certified(x,test):
    for n in (16,15,14,13,12,11,10):
        w=narrow(x,n)
        if w.lo>0 and sign(test(I(w.lo)))<0 and sign(test(I(w.hi)))>0:return w
    raise ArithmeticError(('failed bracket',x))
def real(t):return float((t.lo+t.hi)/2)
def idem(x,eps=12):assert x.lo<=0<=x.hi and x.hi-x.lo<Q(1,10**eps),x.bracket()
def sphere(w,r):
    def entropy(t):
        H=[t**v for v in w];return sum(H),sum(v*x for v,x in zip(w,H))/sum(H)
    def h(t,lg):
        Z,e=entropy(t);return lg(Z)-e*lg(t)-r
    v=middle(.00001,1.,lambda t:h(t,math.log2))
    t=certified(v,lambda t:h(t,log))
    Z,e=entropy(t);P=[t**u/Z for u in w]
    idem(sum(P)-1)
    return t,P,e
def whole(p,P,r):
    f=r/p
    C=(1-(1-P[0])/f).inv()
    b=certified(real(C)**(1/p),lambda x:x**p-C)
    z=[I(1)]+[v*C/f for v in P[1:]]
    lo=I(1);cnt=0
    for A in affine(p):
        d=len(A).bit_length()-1
        g=b**d-sum(z[x]for x in A);cnt+=1
        if A=={0} or d==p:idem(g)
        else:
            assert g.lo>0,(p,A,g.bracket())
            if g.lo<lo.lo:lo=g
    # Conditional law z/C on the full space, rest on singleton zero.
    for j,q in enumerate(P):idem(z[j]/C*f+(1-f if not j else 0)-q)
    cost=r-r*log(b)+sum(h*log(v)for h,v in zip(P,z))
    return cost,b,cnt,lo
def multiply(f,g):
    out=[I(0)]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):out[i+j]+=x*y
    return out
def horner(poly,x):
    y=poly[-1]
    for v in reversed(poly[:-1]):y=y*x+v
    return y
def polys(p,cols,P,K):
    by={}
    for x,y in enumerate(P):
        c=Counter((mask.bit_count(),j)for mask,(A,j,s)in K.items()if x in A)
        types=tuple((a,b,c[a,b])for a,b in sorted(c))
        by[types]=by.get(types,0)+y
    return list(by.items())
def evaluate(C,z,a,n):
    # Expectations of rank and cardinality with the target fixed.
    J=0;S=0
    for poly,weight in C:
        tot=r=f=0
        for d,j,c in poly:
            y=c*z**d*a**j
            tot+=y;r+=j*y;f+=d*y
        J+=weight*r/tot
        S+=weight*f/tot
    return J,S-n*z/(1+z)
def saddle(C,n,k):
    D=[(c,real(w))for c,w in C]
    def locate(z):
        f=lambda a:evaluate(D,z,a,n)[0]-k
        hi=2.
        while f(hi)<0:hi*=2
        return middle(0.,hi,f,57)
    def resid(z):return -evaluate(D,z,locate(z),n)[1]
    z=middle(1.e-5,100.,resid,70)
    return z,locate(z)
def derivative(C,a,n):
    # Sign polynomial for the derivative of sum nu log P_x(z)-n log(1+z).
    prod=[];out=[I(0)]
    for poly,w in C:
        f=[I(0)]*(1+max(d for d,j,c in poly))
        for d,j,c in poly:f[d]+=c*a**j
        g=[(j-n)*x+((j+1)*f[j+1] if j+1<len(f)else 0)for j,x in enumerate(f)]
        prod.append((w,f,g))
    for j,(w,f,g)in enumerate(prod):
        v=[w*x for x in g]
        for l,(v0,h,_)in enumerate(prod):
            if l!=j:v=multiply(v,h)
        out=[x+y for x,y in itertools.zip_longest(out,v,fillvalue=0)]
    while out[-1].lo==out[-1].hi==0:out.pop()
    return out
def cost(C,z,a,n,k):
    ans=k*log(a)+n*log(1+z)
    for g,v in C:
        ans-=v*log(sum(c*z**d*a**j for d,j,c in g))
    return ans
def rate(C,n,k):
    u,v=saddle(C,n,k);a=I(Q(round(1.e14*v),10**14));z=I(Q(round(1.e14*u),10**14))
    # Lower bound by fixing a. Descartes gives exactly one positive
    # critical point, with the right sign on either side.
    poly=derivative(C,a,n)
    signs=[sign(c)for c in poly if c.lo!=0 or c.hi!=0]
    assert signs[0]==1 and signs[-1]==-1 and 0 not in signs and signs==sorted(signs,reverse=True),signs
    zstar=certified(u,lambda x:-horner(poly,x))
    lower=cost(C,zstar,a,n,k)
    # Upper bound by fixing z. The equation for the tilted expected
    # rank has exactly one solution by strict log-convexity in log a.
    astar=certified(v,lambda x:evaluate(C,z,x,n)[0]-k)
    upper=cost(C,z,astar,n,k)
    val=I(lower.lo,upper.hi)
    assert val.hi-val.lo<Q(1,10**10),val.bracket()
    return val,z,a,len(poly)-1
def first(K,p,n,k):
    assert all(p*w>=n*(p-j)for A,j,w in K.values())
    def mean(z,col):return sum(u[col]*z**m.bit_count()for m,u in K.items())/(1+z)**n
    x=middle(1.e-6,500.,lambda x:mean(x,1)-k)
    z=certified(x,lambda v:mean(v,1)-k)
    return I(Q(1,4)),mean(z,2)/(2*n)
def check(name,cols):
    n=len(cols);p=max(cols).bit_length();k=r=Q(p,2)
    W=[sum(dot(x,c)for c in cols)for x in range(1<<p)]
    assert W[0]==0<min(W[1:])
    K=flats(p,cols);v,P,D=sphere(W,r)
    E,b,cnt,margin=whole(p,P,r)
    C=polys(p,cols,P,K)
    O,z,a,deg=rate(C,n,k)
    Z0,O0=first(K,p,n,k)
    if n==1:idem(O-E);idem(O0-Z0)
    else:assert E.hi<O.lo and Z0.hi<O0.lo
    out=dict(name=name,p=p,n=n,affine=cnt,subsets=len(K),degree=deg)
    vals=dict(gibbs=v,Dstar=D/n,Eord=O/n,Ezero=E/n,gap=(O-E)/n,first=Z0,shuffle=O0,b=b,margin=margin,odds=z,tilt=a)
    for key,v in vals.items():
        lo,hi=v.bracket(10);out[key+'_lo']=lo;out[key+'_hi']=hi
        assert v.hi-v.lo<Q(1,10**9)
    return out
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--csv',type=Path)
    args=parser.parse_args();rows=[]
    for name,C in CASES.items():
        row=check(name,C)
        print(name,*[row[key+'_lo']for key in ('Dstar','Ezero','Eord','gap','shuffle')],row['degree'],flush=True)
        rows.append(row)
    if args.csv:
        with args.csv.open('w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
