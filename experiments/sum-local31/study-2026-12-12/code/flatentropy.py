"""Entropy of one block given a containing affine subspace.
No solver for the external search is used here. Both sides of the entropy
bound are evaluated. Counts are normalized by the number of blocks.
"""
from functools import lru_cache
import math,itertools,sys
import numpy as np
from scipy.optimize import minimize,nnls
from scipy.special import logsumexp
from scipy.optimize import brentq
LOG=math.log(2)
def linear(p):
    old={frozenset([0])};ans=[]
    for j in range(p+1):
        ans.extend((tuple(sorted(x)),j)for x in old)
        if j==p:break
        old={x|frozenset(u^z for z in x)for x in old for u in range(1,1<<p)if u not in x}
    return sorted(ans,key=lambda t:(t[1],t[0]))
@lru_cache(None)
def flats(p,cols=(),cosets=True):
    """If cols supplied, restrict to fibers of the given linear forms."""
    q=1<<p
    if cols:
        systems={(tuple(range(q)),p)}
        for c in cols:
            add=set()
            for h,t in systems:
                zero=tuple(i for i in h if not ((i&c).bit_count()%2))
                if zero!=h:add.add((zero,t-1))
            systems.update(add)
        space=sorted(systems,key=lambda t:(t[1],t[0]))
    else:space=linear(p)
    res=[];mask=[]
    for h,t in space:
        if cosets:
            seen=set()
            for i in range(q):
                if i in seen:continue
                k=tuple(sorted(x^i for x in h));seen.update(k)
                res.append((k,t))
        else:res.append((h,t))
    M=np.zeros((len(res),q))
    for j,(v,t) in enumerate(res):M[j,list(v)]=1
    assert len({v for v,t in res})==len(res)
    return M,np.array([t for v,t in res],float),res
def weights(p,cols):return np.array([sum((x&c).bit_count()%2 for c in cols)for x in range(1<<p)],float)
def H(pr):return -(pr*np.log2(np.maximum(pr,1e-295))).sum()
def law(p,cols,R):
    w=weights(p,cols);assert min(w[1:])>0
    def prob(l):
        x=np.exp2(-w*l)
        return x/x.sum()
    l=brentq(lambda t:H(prob(t))-p*(1-R),0.,80.)
    return prob(l)
def evaluate(P,support,capacity=None,primal=True,show=False):
    q=len(P);p=q.bit_length()-1
    M,D,res=support
    assert q==1<<p and M.shape[1]==q
    if capacity is None:capacity=H(P)
    obj=np.r_[-P,capacity]
    def cons(u):return D*u[-1]-np.log(M@np.exp(u[:-1]))
    def grad(u):
        z=M*np.exp(u[:-1])
        return np.c_[-z/z.sum(axis=1,keepdims=True),D]
    start=np.r_[(np.log(P)-math.log(P.max())),.5*LOG]
    x=minimize(lambda v:obj@v,start,jac=lambda v:obj,method='SLSQP',
        bounds=[(-250,0.)]*q+[(0.,LOG)],constraints=[dict(type='ineq',fun=cons,jac=grad)],
        options=dict(maxiter=360,ftol=1.e-12))
    h=x.x;slack=cons(h)
    # A common rescaling makes every constraint feasible.
    ub=(obj@h+max(0.,-slack.min()))/LOG
    z=np.exp(h[:-1]);active=np.where(slack<2.e-6)[0]
    result=dict(ub=ub,lo=0.,mu=h[-1]/LOG,z=z,slack=slack,exp=H(P)-ub,
                active=active,ok=x.success,it=x.nit)
    if primal:
        I=active
        Y=M[I]*z
        Y/=Y.sum(axis=1,keepdims=True)
        a=np.vstack([Y.T,D[I]])
        v=np.r_[P,capacity]
        rho,err=nnls(a,v,maxiter=5000)
        rho/=max(1.,np.max((rho@Y)/P))
        lower=sum(t*H(row)for row,t in zip(Y,rho))
        # Fill residual marginal point masses with singleton actions.
        # If dimension needs adjustment, mix with singleton-only or the
        # whole-space action carrying exactly the required marginal.
        dim=rho@D[I]
        if dim>capacity:lower*=capacity/dim
        elif dim<capacity:
            eps=(capacity-dim)/(p-dim)
            lower=(1.-eps)*lower+eps*H(P)
        result.update(lo=lower,err=err,mass=rho,dim=dim,gap=ub-lower)
        if show:
            print('active',[(res[i],round(w,6))for i,w in zip(I,rho)if w>1.e-6])
    if show:print('interval',result['lo'],ub,'exp',H(P)-ub,'mu',result['mu'],'dual',z)
    return result
def test():
    for p,cols in [(2,[1,2,3]),(3,[1,2,4,7]),(3,[1,2,4,3,7]),(4,[1,2,4,8,15]),
              (4,[1,2,4,8,7,11,13,14]),(4,list(range(1,16)))]:
        P=law(p,cols,.5);print(p,cols)
        for C,B in [((),True),(tuple(cols),True),(tuple(cols),False)]:
            v=evaluate(P,flats(p,C,B),primal=bool(B),show=False)
            print('exp lower',v['exp'],'gap',v.get('gap'),'ok',v['ok'])
if __name__=="__main__":test()
