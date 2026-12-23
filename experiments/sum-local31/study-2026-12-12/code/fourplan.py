from functools import lru_cache
from math import comb
from fourcover import parts,template,optimum
from joinpred import counts as counts_old,MAX
@lru_cache(None)
def volume(m):
    s=parts(m);x=y=sum(comb(z,2)for z in s)
    for i,c in enumerate(s):
        for j in range(i):
            z=template(i,j)
            if z==2:x+=c*s[j]
            elif z==1:y+=c*s[j]
            else:y+=c*s[j]-2*c
    assert x+y==optimum(m)
    return x,y,x
def counts(m,t,plan):
    assert t==4
    mode=plan[0]
    if mode<=6:return counts_old(m,t,plan)
    if mode in (8,10):return counts_old(m,t,(5,100,MAX,0))
    if mode in (7,9,11):return counts_old(m,t,(0,2,0,0))
    if mode==14:return comb(m,2),0,comb(m,2)
    if mode in (12,13):return volume(m)
    raise ValueError(plan)
def plans(m,t):
    assert t==4
    a={'fixed':(0,2,0,0),'path':(5,100,MAX,0)}
    a.update({s:(j,0,0,0)for j,s in enumerate(('linked','linkpath','sweep','sweeppath','reuse','seven','unique','self'),7)})
    return a
if __name__=='__main__':
    for m in (8,21,32,64,100,128,240):
        print(m,{x:counts(m,4,q)for x,q in plans(m,4).items()if x in ('path','fixed','seven','self')})
