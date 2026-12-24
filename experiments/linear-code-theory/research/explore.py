import math
def h(x):
    return -(x*math.log2(x)+(1-x)*math.log2(1-x)) if 0<x<1 else 0.
def invh(y):
    l,r=0.,.5
    for _ in range(65):
        m=(l+r)/2
        if h(m)<y:l=m
        else:r=m
    return (l+r)/2
def e(R,p,mode,delta=None,mem=0):
    A=1-R
    if delta is None:delta=invh(A)
    a=R/2*h(p/R)
    q=(delta-p)/A
    if a>=A or q<0 or p>R:return 1
    y=invh(1-a/A)
    if mode=='coord':
        if q*A>A-a:return 1
        loss=A*h(q)-(A-a)*h(q*A/(A-a))
    if mode=='ball':
        if y<q/2:return 1
        loss=A*(h(y)-q-(1-q)*h((y-q/2)/(1-q)))
    if mode=='nocoll':
        return A*(1-h(q))
    return A*(1-h(q))-.5*(a+min(mem,a))+loss
def opt(f,l,r):
    for _ in range(94):
        u=(2*l+r)/3
        v=(2*r+l)/3
        if f(u)<f(v):r=v
        else:l=u
    return (l+r)/2, f((l+r)/2)
if __name__=='__main__':
    for R in [.1,.15,.2,.25,.3,.333333333,.4,.45,.47,.5,.55,.6,.667,.7,.75,.8,.9,.95]:
        A=1-R
        delta=invh(A)
        print('R=',R,'d=',round(delta,9),'base',round(A*(1-h(delta/A)),10))
        for m in ('coord','ball'):
            p,v=opt(lambda p:e(R,p,m),0,min(delta,R/2))
            print('  ',m,format(p,'.6g'),round(v,12),'gain',format(A*(1-h(delta/A))-v,'.7g'),'mem-exp-unlimited',opt(lambda p:e(R,p,m,mem=1),0,min(delta,R/2)))
