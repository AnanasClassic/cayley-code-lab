"""Independent test generators for the end-to-end panels. No family labels enter a solver."""
from pathlib import Path
import math,random,json,hashlib,collections
from numstudy import d0
from prepare import canonical,random_data,digest
from coveraudit import gen,rank
def rawtext(n,h):return ('\n'.join(f'{v:0{n}b}'[::-1]for v in h)+'\n').encode()
def random_rows(n,k,rng):
    while True:
        a=[rng.getrandbits(n)for _ in range(n-k)]
        if rank(a)==n-k:return a
def check_from_gen(n,g):return gen(rawtext(n,g))[2]
def scramble(n,h,rng,combinations=False):
    a=h.copy();rng.shuffle(a)
    if combinations:
        for i in range(len(h)*16):
            u,v=rng.sample(range(len(h)),2);a[u]^=a[v]
    pi=list(range(n));rng.shuffle(pi)
    return [sum(1<<j for i,j in enumerate(pi)if x>>i&1)for x in a]
def rotate(x,m,r=1):return ((x<<r)|(x>>(m-r)))&((1<<m)-1)
def circulant(rng,j,l,z):
    a=[]
    for i in range(j):
        blocks=[rng.getrandbits(z)for _ in range(l-j)]
        for t in range(z):
            v=1<<(z*(l-j+i)+t)
            for b,u in enumerate(blocks):v|=rotate(u,z,t)<<(z*b)
            a.append(v)
    return a
def orthogonal(rng,k):
    # Transvections v -> v + dot(v,x)x for even x preserve the dot product.
    q=[1<<i for i in range(k)]
    for _ in range(5*k+2):
        x=rng.getrandbits(k)
        if x.bit_count()%2:x^=1
        q=[v^x if (v&x).bit_count()%2 else v for v in q]
    return [v|(1<<(k+i))for i,v in enumerate(q)]
def alpha(m):
    # x^7+x+1, x^8+x^4+x^3+x^2+1, x^9+x^4+1, x^10+x^3+1
    poly={7:0x83,8:0x11d,9:0x211,10:0x409}[m]
    table=[];x=1
    for _ in range((1<<m)-1):
        table.append(x);x<<=1
        if x>>m:x^=poly
    assert len(set(table))==(1<<m)-1 and x==1
    return table
def bch(n,t,m,rng):
    # Shorten a primitive narrow-sense BCH code in a uniformly selected set.
    roots=alpha(m);N=len(roots);cols=rng.sample(range(N),n)
    h=[]
    for a in range(1,2*t+1,2):
        z=[roots[(a*j)%N]for j in cols]
        h.extend(sum(1<<i for i,v in enumerate(z)if v>>u&1)for u in range(m))
    return h
def reed(n,m,d,rng):
    points=rng.sample(range(1<<m),n);g=[]
    for b in range(1<<m):
        if b.bit_count()>d:continue
        g.append(sum(1<<j for j,x in enumerate(points)if x&b==b))
    return check_from_gen(n,g)
def layered(rng,j,l,z,qc=False):
    n=l*z;a=[]
    for b in range(j):
        rows=[0]*z
        for c in range(l):
            p=list(range(z))
            if qc:
                shift=rng.randrange(z);p=p[shift:]+p[:shift]
            else:rng.shuffle(p)
            for u,v in enumerate(p):rows[v]|=1<<(c*z+u)
        a+=rows
    return a
def irregular(n,r,rng):
    while True:
        rows=[0]*r
        for i in range(n):
            for j in rng.sample(range(r),rng.choice((2,3,3,4,4,5,6))):rows[j]|=1<<i
        if min(x.bit_count()for x in rows)>=2:return rows
def iid_weight(n,r,p,rng):
    while True:
        h=[sum(1<<j for j in range(n)if rng.random()<p)for _ in range(r)]
        if rank(h)==r and min(v.bit_count()for v in h)>=2 and len({sum(1<<i for i,x in enumerate(h)if x>>j&1)for j in range(n)}-{0})==n:return h
def embedded(n,k,weight,rng):
    pos=rng.sample(range(n),weight);v=sum(1<<j for j in pos)
    while True:
        h=[rng.getrandbits(n)for _ in range(n-k)]
        h=[a^(1<<pos[0]) if (a&v).bit_count()%2 else a for a in h]
        if rank(h)==n-k:return h
def random_even(n,k,rng):
    while True:
        h=[(1<<n)-1]+[rng.getrandbits(n)for _ in range(n-k-1)]
        if rank(h)==n-k:return h
def sums(n,k,rng):
    v=n//2-3;t=round(v*k/n)
    return random_rows(v,t,rng)+[x<<v for x in random_rows(n-v,k-t,rng)]
def repeat(n,k,rng):
    base=n-min(n//6,n-k-3)
    h=random_rows(base,k,rng)
    for j in range(base,n):h.append((1<<rng.randrange(base))|(1<<j))
    return h
families=['dense','bernoulli','planted','even','self-dual','circulant','qc-dense','permutations','irregular','BCH-short','RM-punctured','direct-sum','repeated']
def create(family,idx,n,k,rng,large=False):
    meta={};m=7 if not large else (9 if n<=511 else 10)
    if family=='dense':h=random_rows(n,k,rng)
    elif family=='bernoulli':
        p=.18 if not large else [.065,.10,.17][idx%3]
        h=iid_weight(n,n-k,p,rng);meta.update(p=p)
    elif family=='planted':
        w=max(3,d0(n,k)-(3 if not large else 5));h=embedded(n,k,w,rng);meta.update(inserted=w)
    elif family=='even':h=random_even(n,k,rng)
    elif family in ('circulant','self-dual'):
        n=2*(n//2)
        h=orthogonal(rng,n//2)if family=='self-dual'else circulant(rng,1,2,n//2)
        if family=='self-dual':assert all(not((x&y).bit_count()%2)for x in h for y in h)
    elif family=='qc-dense':
        j,l=[(2,5),(3,5),(2,6),(3,7),(4,7),(3,6)][idx%6]
        z=round(n/l);n=l*z;h=circulant(rng,j,l,z);meta.update(j=j,l=l,z=z)
    elif family in ('permutations','qc-sparse','mixed-rows','swaps'):
        j,l=[(3,6),(4,8),(3,8),(4,7),(5,9),(5,10)][idx%6]
        z=round(n/l);n=l*z;h=layered(rng,j,l,z,family=='qc-sparse');meta.update(j=j,l=l,z=z)
        if family=='swaps':
            for _ in range(n*j*5):
                a,b=rng.sample(range(len(h)),2);x=h[a]&~h[b];y=h[b]&~h[a]
                if x and y:
                    pi=rng.randrange(n);pj=rng.randrange(n)
                    def choose(u,p):
                        v=(u>>p)<<p or u;return v&-v
                    t=choose(x,pi)|choose(y,pj)
                    h[a]^=t;h[b]^=t
        if family=='mixed-rows':h=scramble(n,h,rng,True)
    elif family=='irregular':h=irregular(n,n-k,rng)
    elif family=='BCH-short':
        if not large:
            prev=n;n=86+(idx*19)%37;k=round(k*n/prev)
        t=max(2,round((n-k)/m))
        h=bch(n,t,m,rng);meta.update(bch_t=t,m=m)
    elif family=='RM-punctured':
        if not large:n=85+(idx*17)%37;d=2 if idx%3==0 else 3
        else:
            m=9 if n<=511 else 10
            d=3 if m==9 and n<354 else 4 if m==9 else 4
        h=reed(n,m,d,rng);meta.update(m=m,degree=d)
    elif family=='direct-sum':h=scramble(n,sums(n,k,rng),rng,True)
    elif family=='repeated':h=scramble(n,repeat(n,k,rng),rng,True)
    else:raise ValueError(family)
    return rawtext(n,h),meta
def spec_exact(i):
    n=[84,94,104,114,124][i//6%5]+(i%3)*2
    rate=[.36,.41,.475,.54,.60,.69][(i%6+2*(i//6))%6]
    return n,round(rate*n)
def build(label,base,groups,count,spec,large=False):
    a=[];saved=set()
    for j,f in enumerate(groups):
        for i in range(count):
            n,k=spec(i);seed=base+j*1000+i
            raw,info=create(f,i,n,k,random.Random(seed),large)
            n,r,t=canonical(raw);k=n-r
            assert t not in saved and k>0 and n<=1024,(f,i,n,k,t)
            saved.add(t)
            title=f'{label}{j:02d}{i:03d}'
            path=Path('inputs',title+'.txt')
            if path.exists():assert path.read_bytes()==raw
            else:path.write_bytes(raw)
            a.append(dict(id=title,n=n,k=k,r=r,w=-1,family=f,seed=seed,params=info,sha=digest(raw),rref=t))
    Path(label+'.json').write_text(json.dumps(a,indent=2)+'\n')
    print(label,len(a),'n',min(x['n']for x in a),max(x['n']for x in a),'k',min(x['k']for x in a),max(x['k']for x in a))
    return a
if __name__=='__main__':build('distance',603417144,families,30,spec_exact)
