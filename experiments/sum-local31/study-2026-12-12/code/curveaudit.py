"""Primal and supporting-plane checks for the entropy constraints.
The executable reads one instance and one log-budget per line.
"""
import json,csv,subprocess,math,random,itertools
from math import fsum,log2,expm1,log
from simplexrate import law,alph,info,wh,maxp
def calculate(examples,exe='build/frontiercalc'):
    data=[]
    for name,C,R,t in examples:
        k=sum(p*a for p,c,a in C)*R
        data.append(' '.join(map(str,[len(C),k,t,*(v for b in C for v in b)])))
    z=subprocess.run([exe],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True)
    records=z.stdout.splitlines();assert len(records)==len(examples)
    rows=[]
    for (name,C,R,t),line in zip(examples,records):
        lam,cut,E,d,f,g,mu,beta,s,*b=map(float,line.split())
        v=b[len(C):];b=b[:len(C)]
        assert len(v)==len(C) and 0<=beta<=1 and 0<=mu<=1
        L=law(C,R);r=L['r'];opt=L['E']
        assert abs(r-sum(p*w for (p,c,a),w in zip(C,b)))<1.e-7,(name,R,t,C,b,v,r)
        assert abs(lam-L['lam'])<1.e-8 and abs(E-opt)<1.e-8
        F=G=D=0.
        for (p,c,a),x,y in zip(C,v,b):
            assert -.0000001<=y<=a+1.e-7 and -1.e-7<=x<=maxp(p)*y+1.e-7
            F+=a*info(p,x/a);G+=y*info(p,x/y) if y>0 else 0
            D+=wh(p,c)*x
        assert abs(D-d)<1.e-8 and abs(F-f)<1.e-8 and abs(G-g)<1.e-8
        assert F>=r-1.e-7 and G>=r-t-1.e-7,(name,C,R,t,E,r,F,G)
        if t==0:
            rest=r;bound=0.
            for p,c,a in sorted(C,key=lambda p:wh(*p[:2])*maxp(p[0])/p[0]):
                v0=min(rest/p,a);rest-=p*v0;bound+=v0*wh(p,c)*maxp(p)
        elif t>=opt:
            bound=L['delta']
        else:
            assert mu>0 and s>0 and beta>0
            # A dual objective. First maximize over b and u exactly class by class.
            total=(1-beta)*mu*r
            for p,c,a in C:
                T=1-2**(-mu*p)
                price=wh(p,c);p0=alph(p)/(alph(p)+2**min(950.,s*price))
                if p0>=T:
                    radius=log2(1+alph(p)*2**(-s*price))-(1-beta)*mu*p
                else:
                    y=(s*price-(1-beta)*log2(alph(p)*(1-T)/T))/beta
                    radius=beta*log2(1+alph(p)*2**(-y))
                total+=a*radius
            bound=(r-(1-beta)*t-total)/s
            if beta<=1.00001e-6:
                # The first entropy constraint is inactive. Evaluate the
                # exact endpoint multiplier instead of the interior proxy.
                coeff=sorted([(log2(1+alph(p)*2**(-s*wh(p,c)))/p,p*a)
                                 for p,c,a in C],reverse=True)
                rem=r;total=0.
                for score,avail in coeff:
                    z=min(rem,avail);total+=z*score;rem-=z
                bound=max(bound,(r-t-total)/s)
        err=abs(d-bound)
        assert err<2.e-6,(name,R,t,err,line)
        row=dict(name=name,R=R,tau=t,E=opt,W=D,per_n=D/L['n'],s=s,mu=mu,mix=beta,
                 F=F,G=G,r=r,gap=d-bound,b=' '.join(map(str,b)),v=' '.join(map(str,v)))
        rows.append(row)
    return rows
def examples():
    yield 'P2',[(1,1,.5),(1,2,.5)]
    yield 'P3',[(1,1,.5),(1,3,.5)]
    yield 'S1',[(1,1,1.)]
    yield 'S2',[(2,1,1.)]
    yield 'S23',[(2,1,.65),(3,1,.35)]
    yield 'S12',[(1,1,.5),(2,1,.5)]
    yield 'P25',[(1,1,.55),(1,2,.3),(1,5,.15)]
    yield 'S123',[(1,1,.4),(1,3,.2),(2,1,.25),(3,1,.15)]
def main():
    inputs=[]
    for name,C in examples():
        for R in [.35,.50,.65]:
            e=law(C,R)['E']
            for i in range(25):inputs.append((name,C,R,e*i/24))
    rng=random.Random(378517345)
    for i in range(150):
        W=rng.sample(list(itertools.product([1,2,3,4],[1,2,3])),rng.randint(2,5))
        n=[rng.randint(1,10)for _ in W];C=[(p,c,a/sum(n))for (p,c),a in zip(W,n)]
        R=rng.uniform(.25,.78);E=law(C,R)['E'];t=rng.random()*E
        inputs.append((f'random-{i}',C,R,t))
    rows=calculate(inputs)
    print(len(rows),'maximum absolute numerical primal-dual gap',max(abs(d['gap'])for d in rows))
    for k,g in itertools.groupby(rows[:600],key=lambda d:(d['name'],d['R'])):
        a=list(g)
        assert all(y['W']<=x['W']+1e-7 for x,y in zip(a,a[1:])),k
        assert all(x['W']+z['W']-2*y['W']>=-5e-7 for x,y,z in zip(a,a[1:],a[2:])),k
        if k[1]==.5:print(k[0],*(round(w['per_n'],6)for w in a[::6]))
    with open('tables/curve-audit.csv','w',newline='')as f:
        out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
if __name__=="__main__":main()
