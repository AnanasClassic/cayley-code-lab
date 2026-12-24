"""Exploratory dual for binary alphabets with positive repetition counts.
Rates below are per distinct bit of the local product. Divide by the weighted
mean count for rates per physical bit. Certified examples are separate.
"""
import math,itertools,sys
def root(fn,lo,hi,n=56):
    for _ in range(n):
        mid=(lo+hi)/2
        if fn(mid)>0:lo=mid
        else:hi=mid
    return (lo+hi)/2
def entropy(p):
    if p<=0 or p>=1:return 0.
    return -p*math.log2(p)-(1-p)*math.log2(1-p)
def logit(p):
    return math.log2((1-p)/p)
def mass(z):
    if z>1000:return 0.
    return 1/(1+2**z)
def parts(s,t=0.):
    K=(1+s+t)/2
    if K>=1.-1.e-14:return K,1.-2**-s,0.
    if s==0:return K,0.,0.
    q=1/(1-K)
    u=root(lambda z: s+math.log2(1-z)+math.log2(1+(z/(1-z))**q)/q,0.,.5)
    v=mass(q*logit(u))if u else 0
    return K,u,v
def h(P,K,u,v,s):
    if P>=u:return 0.
    if P<=v:return K*entropy(P)-s
    return entropy(P)+P*math.log2(u)+(1-P)*math.log2(1-u)
def maximize(fn,lo=0.,hi=1.,steps=49):
    ip=2/(math.sqrt(5)+1);a=lo+(1-ip)*(hi-lo);b=lo+ip*(hi-lo)
    x=fn(a);y=fn(b)
    for it in range(steps):
        if x>y:
            hi,b,y=b,a,x;a=lo+(1-ip)*(hi-lo);x=fn(a)
        else:
            lo,a,x=a,b,y;b=lo+ip*(hi-lo);y=fn(b)
    return (lo+hi)/2
class Example:
    def __init__(self,c,k,alpha=None):
        self.c=c;self.k=k;self.a=alpha or [1/len(c)]*len(c)
        assert abs(sum(self.a)-1.)<1.e-10 and min(c)>0 and 0<k<1
        self.lam=root(lambda x:self.mean([entropy(mass(x*h))for h in c])-(1-k),0.,72.)
        self.p=[mass(self.lam*h)for h in c]
        self.D=self.mean([p*h for p,h in zip(self.p,c)])
        self.n=self.mean(c)
    def mean(self,seq):return sum(u*v for u,v in zip(seq,self.a))
    def solve(self,s,t,wantproof=False,mu=0.):
        if s<=0:return (-mu*t,[])
        K,u,v=parts(s,t)
        if wantproof:
            if u*self.n<=self.D:P=[u]*len(self.c)
            else:
                y=logit(u)
                def point(q):
                    return [mass(max(q*h/K,q*h+y))for h in self.c]
                q=root(lambda x:self.mean([p*h for p,h in zip(point(x),self.c)])-self.D,0.,max(2.,self.lam+1))
                P=point(q)
        else:P=self.p
        g=[h(p,K,u,v,s)for p in P]
        return s*self.k-t*mu+self.mean(g),P
    def best(self,mu=1.,proof=False,steps=48):
        def inner(s):
            if mu>=.5:return 0.
            if mu<=0.:return 1-s
            f=lambda t:self.solve(s,t,proof,mu)[0]
            m=maximize(f,hi=1-s,steps=steps)
            return max([0.,m,1.-s],key=f)
        def fun(s):return self.solve(s,inner(s),proof,mu)[0]
        s=maximize(fun,steps=steps);t=inner(s)
        val,P=self.solve(s,t,proof,mu)
        return val,s,t,P
if __name__=='__main__':
    for c in [(1,),(1,2),(1,5),(1,9),(1,2,4,8)]:
        for k in (.25,.5,.75):
            a=Example(c,k)
            for mu in (0.,1.):
                x,s,t,X=a.best(mu,False,36);y,p,q,Y=a.best(mu,True,36)
                print(c,k,mu,*[round(d,8)for d in (a.D/a.n,x/a.n,y/a.n,(y-x)/a.n,s,p)],*[round(v,5)for v in Y],flush=True)
