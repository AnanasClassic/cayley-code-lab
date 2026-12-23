from math import *
def groups(p,t,g):
    d=p-t
    if not (g>=1 and g<=d-1 and d<=t*g):return None
    h,r=divmod(d,g)
    return [h+1]*r+[h]*(g-r)+[t]
def cost(p,t,g,x):
    a=groups(p,t,g);a[0]-=1;N=p+g+1
    v=log2((1-x)/(1+x))
    y=2**sum(0 for _ in [])
    from collections import Counter
    counts=Counter(a)
    F=prod((1+2**(v*(m+1)))**k for m,k in counts.items())+x*prod((1-2**(v*(m+1)))**k for m,k in counts.items())
    z=log2(F)+(N-1)*log2(1+x)-(g+1)
    f=t/p;h=-f*log2(f)-(1-f)*log2(1-f)
    return (t-h-f*z)/log2(1/x)
def best(p,t,g):
    a,b=.32,.999999
    for _ in range(32):
        u=(2*a+b)/3;v=(a+2*b)/3
        if cost(p,t,g,u)>cost(p,t,g,v):b=v
        else:a=u
    x=round((a+b)*500)/1000;N=p+g+1
    D=cost(p,t,g,x)
    return D*2/(t+1),(p,t,g,N,(p-t)/N,x,D,(t+1)/2,t/p*N/2)
if __name__=='__main__':
    for p in (12,16,24,32,36,40,48,64,80,96,120,128,144,160,192,240,256,320,480,512,640,1024,1800,2048):
        v=[]
        for t in range(2,min(p-1,60)):
            d=p-t
            for R in (.01,.33333,.5,.6,.7,.75,.8,.85,.875,.90,.925,.95):
                g=min(int(round(d/R,7)-p-1),d-1)
                if groups(p,t,g):
                    u,z=best(p,t,g)
                    if u>1:v.append((z[4],u,z))
        if v:
            r,u,z=max(v,key=lambda e:(floor(e[0]*1000+1.e-6),e[1]))
            print(p,round(r,4),round(u,5),*z)

