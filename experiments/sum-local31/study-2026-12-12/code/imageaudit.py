"""Independent orbit and weighted-affine-image certificate arithmetic."""
from coveraudit import rank
from collections import Counter
import math,operator,functools
def cycle(j,z,d):return (j//z)*z+(j+d)%z
def verify(info,win):
    n,h,g,v=info;k=len(g);W=win['w'];b=win['b']
    z,gap,d,rk,parity,patterns=win['orbit']
    assert z>=3 and n%z==0
    # Act on each generator row and check all original equations.
    def rot(x):
        a=(1<<z)-1;y=0
        for j in range(0,n,z):
            bits=(x>>j)&a
            y|=(((bits>>1)|((bits&1)<<(z-1)))<<j)
        return y
    for row in g:
        y=rot(row)
        assert not any((y&mask).bit_count()%2 for mask in h)
    tallies=Counter();P=[];rhs=[];charges=[]
    for q,s,ev,U in win['sets']:
        for j in U:tallies[(j-1)//z]+=1
        if not ev:
            charges.append(1)
            for u in range(z):
                P.append(functools.reduce(operator.xor,(v[cycle(j-1,z,u)] for j in U),0))
                rhs.append(q%2)
    assert max(tallies.values())==b
    assert b*W-z*sum(Q for Q,*_ in win['sets'])==gap
    if gap<0:
        assert (d,rk,parity,patterns)==(0,0,-1,0)and 'image'not in win
        return z,None
    for j in range(n//z):
        if tallies[j]==b:continue
        charges.append(b-tallies[j]);P.extend(v[j*z:(j+1)*z]);rhs.extend([0]*z)
    assert d==len(P)==z*len(charges)and rank(P)==rk
    assert k-rk<=12 and d-rk<=64 and 0<=gap<=20
    even=not any(x.bit_count()%2 for x in g)
    if even:assert W%2==0
    assert parity==(gap%2 if gap<b or even or b%2==0 else -1)
    # Independent counting by distributions of group sizes. Anchor one
    # of the selected positions in the earliest nonempty orbit.
    free=[1]+[0]*gap;cnt=int(parity!=1)
    for charge in reversed(charges):
        for weight in range(1,1+min(z,gap//charge)):
            q=weight*charge
            cnt+=math.comb(z-1,weight-1)*sum(free[j]for j in range(1+gap-q)if parity<0 or (j+q)%2==parity)
        free=[sum(math.comb(z,w)*free[u-w*charge]for w in range(min(z,u//charge)+1))for u in range(gap+1)]
    assert patterns==cnt
    if 'image'in win:
        seen,accepted,checked,lower,elapsed=win['image']
        assert seen==cnt and 0<=accepted<=cnt and checked==accepted*(1<<(k-rk))
        if rk==d:assert seen==accepted
    return z,(P,rhs,charges,parity,gap)
def decisions(m,t,mode,q,B,win,step):
    from mergetest import trace,counts
    if mode!=9:raise ValueError(mode)
    action,manual,*z=win['decision'][str(step)]
    assert (action,manual)==(q,B) and len(z)==2*t-1 and action>=30
    if manual:
        assert action==30 and manual in(23,25)
        return counts(m,t,(manual,(t+1)//2 if manual==23 else 100,m//2 if manual==23 else 5000000,0))
    return trace(m,t,z[:t],z[t:])[:3]
