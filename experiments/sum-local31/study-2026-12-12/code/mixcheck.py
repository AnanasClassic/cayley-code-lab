"""Numerical primal and dual checks for the whole-block quota relaxation."""
from math import log2,exp2,expm1,log,log1p
import subprocess,random,sys,csv,json
from ordercert import CASES
def softplus(x):return max(x,0)+log1p(2**(-abs(x)))/log(2)
def entropy(q):return -sum(x*log2(x)for x in q if x>0)
def h(x):return entropy([x,1-x])
def profile(c):
    p=max(c).bit_length()
    return [sum((x&v).bit_count()%2 for v in c)for x in range(1,1<<p)]
def generate(count):
    rng=random.Random(93843115);X=[]
    for n,c in CASES.items():
        for j in (0,.05,.16,.25,.5,1.):
            p=max(c).bit_length();X.append((n,[(c,1)],p/2,p/2*j))
    for j in range(count):
        A=[]
        for _ in range(rng.randint(1,5)):
            p=rng.randint(1,5);w=[1<<i for i in range(p)]
            w.extend(rng.choices(range(1,1<<p),k=rng.randint(0,8)))
            if j%3==0:w+=[1]*rng.randint(2,19)
            A.append((w,rng.randint(1,18)))
        m=sum(max(c).bit_length()*a for c,a in A)
        k=m*rng.uniform(.15,.83)
        X.append(('trial'+str(j),A,k,rng.choice([.001,1.,.04,rng.random()])*(m-k)))
    return X
def line(A,k,t):
    T=[[max(c).bit_length(),len(c),a,*profile(c)]for c,a in A]
    return ' '.join(map(str,[len(A),k,t,*sum(T,[])]))
def check(name,A,k,t,row):
    lam,E,s,pr,beta,f,g,j,d,*C=map(float,row.split())
    L=len(A);assert len(C)==2*L
    F=G=J=D=0.;m=sum(max(c).bit_length()*a for c,a in A);r=m-k
    total=pr*r
    for (c,a),b,u in zip(A,C[:L],C[L:]):
        p=max(c).bit_length();w=profile(c)
        assert 0<=b<=a+1.e-10 and 0<=u<=b+1.e-10,(b,a,u)
        Z=[exp2(-s*y)for y in w];l=log2(sum(Z))
        U=[q/sum(Z)for q in Z];h1=entropy(U)
        F+=a*h(u/a)+u*h1;G+=(b*h(u/b)if b>0 else 0)+u*h1
        J+=b*p;D+=u*sum(y*q for y,q in zip(w,U))
        if beta>0:
            cutoff=-expm1(-pr*p*log(2)/(1-beta))
            if sum(Z)/(1+sum(Z))>=cutoff:
                v=softplus(l)-pr*p
            else:
                v=beta*softplus((l-pr*p-(1-beta)*log2(cutoff))/beta)
            total+=a*v
    assert max(abs(u-v)for u,v in zip((F,G,J,D),(f,g,j,d)))<1.e-7
    if t:
        bound=(r-(1-beta)*min(t,r)-total)/s
    else:
        rem=r;bound=0
        for c,a in sorted(A,key=lambda x:len(x[0])/max(x[0]).bit_length()):
            p=max(c).bit_length();q=min(rem,p*a);rem-=q
            bound+=q*len(c)/2/p
    err=abs(D-bound)
    resid=max(abs(r-J),r-F,r-t-G,0)
    return dict(case=name,M=m,K=k,t=t,F=F,G=G,J=J,beta=beta,s=s,h=pr,D=D,bound=bound,error=err,residual=resid,scale=m)
def run(count,exe='build/mixcalc'):
    X=generate(count)
    data='\n'.join(line(a,k,t)for name,a,k,t in X)
    output=subprocess.run([exe],text=True,input=data+'\n',capture_output=True,check=True)
    records=output.stdout.splitlines();assert len(records)==len(X)
    R=[]
    for z,b in zip(X,records):
        try:R.append(check(*z,b))
        except Exception:print(z,b);raise
    for key in ('error','residual'):
        worst=max(R,key=lambda v:v[key]/v['scale'])
        print(len(R),key,max(v[key]for v in R),worst[key]/worst['scale'],worst)
        assert worst[key]/worst['scale']<1.e-5
    with open('tables/mix-audit.csv','w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=R[0]);writer.writeheader();writer.writerows(R)
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 350)
