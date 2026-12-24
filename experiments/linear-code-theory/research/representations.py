from explore import h,invh,opt
from math import log2
def loss(q,beta):
    y=invh(1-beta)
    if q>2*y*(1-y):return beta-1+h(q)
    return h(y)-q-(1-q)*h((y-q/2)/(1-q))
def erep(R,p,f,delta=None,mem=0.,details=False):
    A=1-R
    if delta is None:delta=invh(A)
    u=p*f/2
    if u>R/2 or p>delta:return 1
    a=R*h(u/R)
    if a>A:return 1
    q=(delta-p)/A
    H=R*h(p/R)
    Q=A*(1-h(q))
    g=p+(R-p)*h((u-p/2)/(R-p))
    d=A*loss(q,a/A)
    val=Q-H+1.5*a-min(mem,a)*.5+max(0,d-g)
    if details:return dict(R=R,p=p,u=u,a=a,q=q,Q=Q,H=H,repr=g,loss=d,z=invh(1-a/A),val=val,gain=A*(1-h(delta/A))-val)
    return val
if __name__=='__main__':
    for R in [.25,.3333,.40,.45,.5,.55,.6,.7,.8,.9]:
        delta=invh(1-R)
        for mem in [0,1]:
            f,v=opt(lambda f:opt(lambda y:erep(R,2**y,f,delta,mem),-42,log2(min(delta,R/f)))[1],1,1.975)
            y,v=opt(lambda y:erep(R,2**y,f,delta,mem),-42,log2(min(delta,R/f)))
            print('mode',mem,'f=',round(f,8),{k:round(v,11)for k,v in erep(R,2**y,f,delta,mem,True).items()})
