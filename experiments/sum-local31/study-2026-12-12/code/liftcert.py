"""Rational certificates of hit and universal-proof exponents.

The real-valued optimizer in liftlaw proposes witnesses only. Rational
intervals validate each trial point, and the simplex is covered in full
using convex upper bounds on subsegments or subtriangles.
"""
import math,csv,sys,itertools
from fractions import Fraction as Q
from functools import lru_cache
from liftlaw import Example,root,logit,mass,parts
BITS=126;S=1<<BITS
# Outward-rounded positive elementary functions. Logs are base two.
def down(z):return z.numerator//z.denominator
def up(z):return -down(-z)
@lru_cache(maxsize=50000)
def ln(v):
    assert 1<=v<=2
    z=(v-1)/(v+1);L=down(S*z);H=up(S*z)
    u=V=0;p=L;q=H
    for j in range(48):
        u+=2*p//(2*j+1);V+=-(-2*q//(2*j+1))
        p=(p*L*L)//(S*S);q=-((-q*H*H)//(S*S))
    assert 3*S<=3**97
    return u,V+1
L2,H2=ln(Q(2))
@lru_cache(maxsize=50000)
def log(v):
    v=Q(v);assert v>0
    j=v.numerator.bit_length()-v.denominator.bit_length()
    if v<2**j if j>=0 else v<Q(1,1<<-j):j-=1
    a,b=ln(v/(Q(2)**j))
    return Q(j)+Q(a,H2),Q(j)+Q(b,L2)
@lru_cache(maxsize=50000)
def ex(y):
    # Upper bound on 2**y. The Taylor tail at w<1 is <= 2/49!.
    y=Q(y)
    if y<-BITS:return Q(1,S)
    j=down(y);u=up((y-j)*H2)
    assert 0<=u<S and 2*S<=math.factorial(49)
    term=total=S
    for i in range(1,49):
        term=-(-term*u//(i*S));total+=term
    return Q(total+1,S)*(Q(2)**j)
def power(x,q):
    assert 0<=x<=1 and q>0
    if not x or x==1:return x
    return ex(log(x)[1]*q)
def H(p):
    p=Q(p)
    if p in (0,1):return Q(),Q()
    a,b=log(p);c,d=log(1-p)
    return -p*b-(1-p)*d,-p*a-(1-p)*c
def approx(v):
    return Q(round(float(v)*10**14),10**14)
def prob(v):
    return max(Q(1,10**18),min(Q(1),approx(v)))
def decimal(q,upper,fig=10):
    D=10**fig;a=(up if upper else down)(q*D)
    return ('-'if a<0 else '')+str(abs(a)//D)+'.'+str(abs(a)%D).zfill(fig)

def nu(c,k):
    lo=Q(0);hi=Q(1)
    def vec(x):return [x**j/(1+x**j)for j in c]
    for _ in range(53):
        z=(lo+hi)/2
        e=list(zip(*map(H,vec(z))))
        if sum(e[0])>(1-k)*len(c):hi=z
        elif sum(e[1])<(1-k)*len(c):lo=z
        else:raise ArithmeticError('root bracket')
    return list(zip(vec(lo),vec(hi)))
def witness(s,t,p):
    # A positive vector z in the dual body. Compute a dual candidate
    # approximately and divide by a rigorous bound on both constraints.
    K,u,v=parts(float(s),float(t))
    x=float(p)
    if x>=u:z=(1-x,x)
    elif x<=v:z=(2**-float(s)*(1-x)**(1-K),2**-float(s)*x**(1-K))
    else:z=(1-u,u)
    a,b=map(prob,z)
    assert a>=b>0
    if s+t==1:scale=max(a+b,a*ex(s))
    else:
        q=Q(2)/(1-s-t)
        h=power(a,q)+power(b,q)
        scale=max(a+b,ex(s+log(h)[1]/q))
    y=a/scale;v=b/scale
    assert y+v<=1 and 0<v<=y
    return y,v
def bound(s,t,a,g):
    # Upper bound on log2 sup z0+a*z1. g is a freely chosen chord parameter.
    assert 0<=g<=a<=1
    if a==1:return Q()
    K=(1+s+t)/2
    h=-s+K*log(1+power(g,1/K))[1]
    if a==g:return h
    return log(((1-a)*ex(h)+(a-g))/(1-g))[1]

class Problem:
    def __init__(self,c,k,mu,proof):
        self.c=c;self.k=k;self.mu=mu;self.proof=proof
        self.B=len(c);self.N=sum(c)
        self.P=nu(c,k)
        self.D=[sum(x[j]*i for i,x in zip(c,self.P))for j in (0,1)]
        self.A=Example(c,float(k))
        self.lower,self.s,self.t=self.feasible()
    def feasible(self):
        _,s,t,P=self.A.best(float(self.mu),self.proof,steps=39)
        s=max(Q(1,10**10),min(1-Q(1,10**10),approx(s)))
        t=max(Q(0),min(1-s,approx(t)))
        if self.proof:
            X=[prob(p)for p in P];cost=sum(p*w for p,w in zip(X,self.c))
            X=[p*min(Q(1),self.D[0]/cost)for p in X]
            assert sum(p*w for p,w in zip(X,self.c))<=self.D[0]
            vals=[(x,x)for x in X]
        else:vals=self.P
        low=(s*self.k-t*self.mu)*self.B
        for a,b in vals:
            assert 0<a<=b<=Q(1,2)
            z,y=witness(s,t,(a+b)/2)
            low+=H(a)[0]+log(z)[0]+b*log(y/z)[0]
        return low/self.N,s,t
    def patch(self,points):
        n=len(points)
        s,t=(float(sum(p[i]for p in points)/n)for i in (0,1))
        K,u,v=parts(s,t)
        if K>=1.-1.e-14:gamma=Q()
        else:gamma=approx((u/(1-u))**(K/(1-K)))
        if self.proof:
            y=logit(u)
            def value(r):
                return sum(w*mass(max(r*w/K,r*w+y))for w in self.c)/self.B-self.A.D
            theta=root(value,0.,max(2.,self.A.lam+1))
            alpha=prob(2**-theta);prices=[alpha**w for w in self.c]
            extra=-self.D[1]*log(alpha)[0]
        else:
            prices=[Q(1)if p>=u else prob((p/(1-p))**K if p<=v else p*(1-u)/(u*(1-p)))for p in self.A.p]
            extra=sum(-p[1]*log(a)[0]for a,p in zip(prices,self.P))
        def endpoint(x,y):
            total=(x*self.k-y*self.mu)*self.B+extra
            for a in prices:total+=bound(x,y,a,min(a,gamma))
            return total/self.N
        return max(endpoint(x,y)for x,y in points)
    def upper(self,tol):
        O=Q(0),Q(0);U=Q(1),Q(0);V=Q(0),Q(1)
        if self.mu==0:stack=[(U,V)]
        elif self.mu>=Q(1,2):stack=[(O,U)]
        else:stack=[(O,U,V)]
        ans=Q();count=0;cells=0
        def mid(x,y):return tuple((a+b)/2 for a,b in zip(x,y))
        while stack:
            w=stack.pop()
            v=self.patch(w);count+=1
            if count>30000:raise ArithmeticError('trial lower bound or numerical resolution inadequate')
            if v<=self.lower+tol:
                ans=max(ans,v);cells+=1;continue
            u,b=w[:2];ab=mid(u,b)
            if len(w)==2:stack.extend(((u,ab),(ab,b)))
            else:
                j=w[2];bc=mid(b,j);ca=mid(u,j)
                stack.extend(((u,ab,ca),(ab,b,bc),(ca,bc,j),(ca,ab,bc)))
        assert self.lower<=ans<=self.lower+tol
        return ans,cells
    def result(self,tol):
        u,n=self.upper(tol)
        return dict(counts=' '.join(map(str,self.c)),k=str(self.k),mu=str(self.mu),quantity='proof'if self.proof else'hit',
            delta_lo=decimal(self.D[0]/self.N,False,12),delta_hi=decimal(self.D[1]/self.N,True,12),
            lo=decimal(self.lower,False),hi=decimal(u,True),witness_s=str(self.s),witness_t=str(self.t),cells=n)
def paper():
    for c in [(1,),(1,2),(1,5),(1,9)]:
        for mu in [Q(),Q(1,40),Q(1,2)]:
            for proof in (False,True):yield Problem(c,Q(1,2),mu,proof)
def main(dst):
    out=[]
    for p in paper():
        u=p.result(Q(1,10**8))
        out.append(u)
        print(*u.values(),flush=True)
    with open(dst,'w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
if __name__=='__main__':main(*sys.argv[1:])
