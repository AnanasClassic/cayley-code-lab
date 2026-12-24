"""Rigorous limiting constants in the two-basis paper. Fractions only."""
from fractions import Fraction as Q
import math,csv,sys
def D(p,x):return p-(p+1)*x+x**(p+1)
def miss(p,x):return 1-(p+1)*x**p+p*x**(p+1)
def disjoint(p,x,t):
    """Probability at least two of p+1 positions hit every one of t late intervals."""
    N=p+1;a=1-x
    assert 0<=a<=1 and t*a<=1
    counts=[Q(0)]*(N+1);counts[0]=Q(1)
    for _ in range(t):
        new=[Q(0)]*(N+1)
        for k,r in enumerate(counts):
            if r:
                for d in range(2,N-k+1):
                    new[k+d]+=r*math.comb(k+d,d)*a**d
        counts=new
    return sum(math.comb(N,k)*r*(1-a*t)**(N-k)for k,r in enumerate(counts))
def root(p,b,s,v=1):
    if p*v<=s:return Q(0),Q(0)
    assert b+s>0 and b>=0 and s>=0
    a=Q(0);c=Q(1)
    for _ in range(60):
        x=(a+c)/2
        if D(p,x)*v>s+b*x:a=x
        else:c=x
    assert D(p,a)*v>=s+b*a and D(p,c)*v<=s+b*c
    return a,c
def excess(p,b,s,v):
    y=root(p,b,s,v)
    return tuple(v*(1-(1-z)**(p+1))for z in y)
def bracket(a,b,d=8):
    assert a<=b and b-a<Q(1,10**(d+1))
    u=10**d
    return tuple(str(j//u)+'.'+str(j%u).zfill(d)for j in ((a*u)//1,-((-b*u)//1)))
def promise(p,b,s):
    # h(alpha)+alpha*(log(2**p-1)+1)<p by clearing denominators.
    t=b+s;x=t.numerator;y=t.denominator
    return t<1-Q(1,1<<p)and y**y*(2*((1<<p)-1))**x < (1<<(p*y))*x**x*(y-x)**(y-x)
def constants(p,b,s):
    b=Q(b);s=Q(s)
    assert promise(p,b,s)
    t=(p+1)//2+1
    l,u=root(p,b,s)
    r0,r1=miss(p,u),miss(p,l)
    a0,a1=disjoint(p,u,2),disjoint(p,l,2)
    assert r0>0 and a0>=0 and r0*r0>a1 and r1<b+s
    if p>=3:assert a0>0
    if s+b<=Q(1,3):
        assert (1-l)*t<1 and disjoint(p,l,t)==0 and disjoint(p,u,t-1)>0
    length=p+1+b
    v=dict(p=p,beta=str(b),sigma=str(s),rate=str((p-s)/length),passes=t if t*(1-l)<1 else '')
    def put(s,x,y):
        a,b=bracket(x,y)
        v[s+'_lo']=a;v[s+'_hi']=b
    put('saturation',l,u);put('miss',r0,r1)
    put('base',(b+s)/length,(b+s)/length)
    for name,i,j in [('random',r0*r0,r1*r1),('opposite',a0,a1)]:
        put(name+'_miss',i,j)
        w0,w1=excess(p,b,s,i)[0],excess(p,b,s,j)[1]
        put(name+'_extra',w0,w1)
        put(name,(b+s+w0)/length,(b+s+w1)/length)
    return v
def run(path=None):
    rows=[]
    for b,s in [(Q(1,4),0),(0,Q(1,4)),(Q(1,5),Q(1,5)),(0,Q(3,5))]:
        for p in (2,3,4,5,6,8,10,12,16,24):
            if not promise(p,b,s):continue
            u=constants(p,b,s)
            rows.append(u)
            if p in (2,4,6,12):
                print(p,b,s,*[u[t]for t in ('passes','saturation_lo','miss_lo','opposite_miss_lo','base_lo','opposite_lo','random_lo')])
    if path:
        with open(path,'w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run(*sys.argv[1:])

