"""Rigorous intervals for entropy exponents in twopass.pdf, standard library only."""
import sys,csv,math
from fractions import Fraction as Q
import passlaw as p0
scale=1<<112
def series(v):
    """Enclose ln(v) for 1<=v<=2 by integer arithmetic, unit 2^-112."""
    assert 1<=v<=2
    z=(v-1)/(v+1)
    lo=(z*scale)//1;hi=-((-z*scale)//1)
    left=right=0
    lx=lo;hx=hi
    terms=40
    for i in range(terms):
        left+=2*lx//(2*i+1)
        right+=-((-2*hx)//(2*i+1))
        lx=(lx*lo*lo)//(scale*scale)
        hx=-((-hx*hi*hi)//(scale*scale))
    assert 3*scale<=3**(2*terms+1)
    return left,right+1
ln2=series(Q(2))
def log(v):
    v=Q(v)
    assert v>0
    a=v.numerator.bit_length()-v.denominator.bit_length()
    if v<2**a if a>=0 else v<Q(1,1<<-a):a-=1
    w=v/(Q(2)**a)
    lo,hi=series(w)
    return a+Q(lo,ln2[1]),a+Q(hi,ln2[0])

def calc(N,b,g,z):
    # local mass, physical weight mean, entropy
    E=((1+z)**N+(1-z)**N)/2
    q=N*z*((1+z)**(N-1)-(1-z)**(N-1))/(2*E)
    u=1-g;v=b+g*N
    d=u*q+v*z/(1+z)
    A=log(E);C=log(1+z);L=log(z)
    return d,(u*A[0]+v*C[0]-d*L[1],u*A[1]+v*C[1]-d*L[0])
def bracket(N,b,g,target,entropy=False):
    a=Q(0);c=Q(1)
    assert target>0
    for _ in range(50):
        z=(a+c)/2;d,h=calc(N,b,g,z)
        low,high=h if entropy else (d,d)
        if high<target:a=z
        elif low>target:c=z
        elif not entropy and low==high==target:a=c=z;break
        else:raise ArithmeticError('root too close to a midpoint')
    da,ha=calc(N,b,g,a);dc,hc=calc(N,b,g,c)
    if entropy:
        assert ha[1]<target<hc[0]
        return da,dc
    assert da<=target<=dc
    return ha[0],hc[1]
def data(p,b,s):
    b=Q(b);s=Q(s);N=p+1
    xlo,xhi=p0.root(p,b,s)
    rlo,rhi=p0.miss(p,xhi),p0.miss(p,xlo)
    olo,ohi=p0.disjoint(p,xhi,2),p0.disjoint(p,xlo,2)
    assert 0<olo<ohi<rlo**2<rhi**2<1 and p0.promise(p,b,s)
    dlo,dhi=bracket(N,b,0,b+s,True)
    rec={'p':p,'beta':str(b),'sigma':str(s),'rate':str((p-s)/(N+b))}
    def put(key,x,y):
        rec[key+'_lo'],rec[key+'_hi']=p0.bracket(x,y)
    put('delta',dlo/(N+b),dhi/(N+b))
    put('ideal',(b+s)/(2*(N+b)),(b+s)/(2*(N+b)))
    prev='ideal'
    for k,i,j in [('reverse',olo,ohi),('random',rlo**2,rhi**2),('first',rlo,rhi),('empty',1,1)]:
        a=bracket(N,b,i,dlo)[0]
        c=bracket(N,b,j,dhi)[1]
        put(k,a/(2*(N+b)),c/(2*(N+b)))
        assert rec[prev+'_hi']<rec[k+'_lo']
        prev=k
    for k,i,j in [('half',0,0),('halfreverse',olo,ohi),('halfrandom',rlo**2,rhi**2)]:
        a=bracket(N,b,i,dlo/2)[0]
        c=bracket(N,b,j,dhi/2)[1]
        put(k,a/(N+b),c/(N+b))
    return rec
def run(path=None):
    rows=[]
    for b,s in [('1/4',0),(0,'1/4'),('1/5','1/5'),(0,'3/5')]:
        for p in (3,4,6,8,12,24):
            if not p0.promise(p,Q(b),Q(s)):continue
            u=data(p,b,s);rows.append(u)
            if p in (4,6,12):
                print(p,b,s,*[u[k+'_lo']for k in ('delta','ideal','reverse','random','empty','half')])
    if path:
        with open(path,'w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run(*sys.argv[1:])
