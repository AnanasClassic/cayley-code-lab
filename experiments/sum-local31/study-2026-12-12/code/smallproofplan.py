"""A new open set on which an independent exact distance is affordable for every matrix."""
from pathlib import Path
import math,random,json,collections
from prepare import canonical,digest
from web171plan import freeze
from devbank import bank
from cert48plan import panel
import panels as p
from coveraudit import gen,rank
from modern import PROOFS
FS=['uniform','low-rate','high-rate','even','biased','sparse','sum','repeat','checks','hamming','tensor','circulant']
KS=[18,20,22,24,25,26,28,30]

def matrix(f,k,rng):
    r=rng
    n=r.randrange(2*k,4*k)
    if f=='uniform':h=p.random_rows(n,k,r)
    elif f=='low-rate':n=r.randrange(5*k,8*k);h=p.random_rows(n,k,r)
    elif f=='high-rate':n=r.randrange(k+6,round(1.7*k));h=p.random_rows(n,k,r)
    elif f=='even':h=p.random_even(n,k,r)
    elif f=='biased':h=p.iid_weight(n,n-k,.21,r)
    elif f=='sparse':
        n=r.randrange(2*k,3*k)
        h=[1<<i for i in range(n-k)]
        for t in range(n-k,n):
            for i in r.sample(range(n-k),r.choice([3,3,4,5,6])):h[i]|=1<<t
    elif f=='sum':h=p.sums(n,k,r)
    elif f=='repeat':h=p.repeat(n,k,r)
    elif f=='checks':
        a=[];n=0
        for j in range(r.randrange(math.ceil(.65*k),k+2)):
            m=r.randrange(3,8)
            a.append(((1<<m)-1)<<n);n+=m
        n+=r.randrange(0,6)
        assert n>k+len(a)
        h=a
        while len(h)<n-k:
            v=r.getrandbits(n)
            if rank([*h,v])>len(h):h.append(v)
    elif f=='hamming':
        z=r.randrange((k+4)//4+1,(k+4)//4+9)
        n=z*7
        rows=[sum(((j>>b)&1)<<(j-1)for j in range(1,8))for b in range(3)]
        g=gen(p.rawtext(7,rows))[2];base=[x<<(7*j)for j in range(z)for x in g]
        use=p.random_rows(4*z,4*z-k,r)
        G=[sum(1<<l for l in range(n)if sum(y>>l&1 for j,y in enumerate(base)if x>>j&1)%2) for x in use]
        h=p.check_from_gen(n,G)
    elif f=='tensor':
        a=r.choice([v for v in range(2,math.isqrt(k)+1)if k%v==0]);b=k//a
        x=a+r.randrange(2,a+6);y=b+r.randrange(2,b+6)
        g=p.random_rows(x,x-a,r);gg=p.random_rows(y,y-b,r)
        n=x*y
        G=[sum(t<<(i*y) for i in range(x)if s>>i&1)for s in g for t in gg]
        h=p.check_from_gen(n,G)
    elif f=='circulant':
        t=r.randrange(2,8)
        n=k*t
        h=p.circulant(r,t-1,t,k)
    else:raise KeyError(f)
    h=p.scramble(n,h,r,f in ('checks','hamming','tensor','repeat','sum'))
    assert rank(h)==n-k
    return p.rawtext(n,h)

def generate():
    deny=bank('smallproof');H=[]
    for a,f in enumerate(FS):
        for j,k in enumerate(KS):
            i=f'smallproof{a:02d}{j:02d}'
            for z in range(250):
                seed=432710900+a*10000+j*300+z
                raw=matrix(f,k,random.Random(seed));n,r,s=canonical(raw)
                assert n-r==k
                if n>256 or (n,k)in deny:continue
                deny.add((n,k));p0=Path('inputs',i+'.txt')
                if p0.exists():assert p0.read_bytes()==raw
                else:p0.write_bytes(raw)
                H.append(dict(id=i,n=n,k=k,r=r,rref_sha256=s,sha256=digest(raw),seed=seed,
                   attempt=z,rep=j,family=f,block='k'+str(k),stage='smallproof'))
                break
            else:raise RuntimeError((f,k))
    assert len({h['rref_sha256']for h in H})==len(H)==96
    assert len({(h['n'],h['k'])for h in H})==96
    print('all dimensions',min(h['n']for h in H),max(h['n']for h in H),max(h['attempt']for h in H))
    print('independent reference work',sum((1<<h['k'])-1 for h in H))
    print(freeze(Path('smallproof.json'),H))
    return H
def arms():
    d={'local':json.load(open('results/common48/plan.json'))['methods']['local']}
    d.update({m:m for m in ['Table11','Table12','Table13','Table14','Table15','BZ5','BZ-vector','GUAVA-MW','m4riCC','MIP-SCIP','CLISAT','peel',*PROOFS]})
    return d
if __name__=='__main__':panel(generate(),arms(),30.,45503889,503128986,'smallproof','smallproof')
