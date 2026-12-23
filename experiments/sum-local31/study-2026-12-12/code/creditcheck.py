"""Independent exact reconstruction and work-count audit for cyclic information blocks."""
from kumardata import *
from coveraudit import brute
from functools import reduce,lru_cache
from operator import xor
from math import comb,gcd
from fractions import Fraction
import tempfile,subprocess
@lru_cache(None)
def cardinality(m,t,how):
    if how==0:return comb(m,t)
    if how==1:return comb(m-1,t-1)
    # Forward dynamic program by prefix length with fixed density.
    v=[1]+[0]*t
    for i in range(1,m+1):
        for j in range(t,0,-1):v[j]=(v[j]+v[j-1])if j*m<=t*i else 0
    if gcd(t,m)==1:assert m*v[t]==comb(m,t)
    # Bizley's rational paths recurrence, an independent exact count.
    a=gcd(t,m);M=m//a;T=t//a
    w=[1]
    for j in range(1,a+1):
        q=sum(comb(i*M,i*T)*w[j-i]for i in range(1,j+1))
        assert not q%(j*M);w.append(q//(j*M))
    assert w[-1]==v[t]
    return v[t]
def fits(x,m,t,rule,stride):
    if rule==0:return True
    if rule==1:return bool(x>>(stride*(m-1)%m)&1)
    v=0
    for j in range(m):
        v+=((x>>(j*stride%m))&1)
        if v*m>(j+1)*t:return False
    return True
def lift(y,g):return reduce(xor,(v for i,v in enumerate(g)if y>>i&1),0)
def verify(n,g,h,raw,settings,truth=None,verbose=False):
    mode,bonus,last,counting,stride,rev=settings
    lines=[x.split()for x in raw.splitlines()];r=lines[-1]
    assert r[0]=='R' and r[1]in ('timeout','exact')
    m=len(g);l=n//m;mask=(1<<m)-1
    assert (int(r[2]),int(r[3]))==(n,m)and gcd(stride,m)==1
    ub=n+1;visits=total=0;events=0
    for a in range(l):
        assert rank((v>>(a*m))&mask for v in g)==m
        assert all(((x>>(a*m))&mask).bit_count()%2==1 for x in g)
        assert [rotate((g[0]>>(a*m))&mask,m,q)for q in range(m)]==[(x>>(a*m))&mask for x in g]
    order=[]
    for t in range(1,m+1):
        for j in range(l):
            order.append((t,l-1-j if rev else j,l*t+(j+j%2 if bonus==3 else j*bonus)))
    orbits={};steps=[]
    for z in lines[:-1]:
        if z[0]=='W':
            w,*pts=map(int,z[2:])
            assert w==len(pts)==len(set(pts)) and 0<w<ub and 1<=min(pts)<=max(pts)<=n
            x=sum(1<<(j-1)for j in pts);assert x==lift(x&mask,g)
            assert all(not ((x&y).bit_count()%2)for y in h)
            ub=w;events+=1
        elif z[0]=='J':
            t,b,lower,c,d=map(int,z[1:6])
            point=order.index((t,b,lower),visits)
            assert all(y>ub-1+counting for _,_,y in order[visits:point])
            visits=point
            assert d==ub and c==cardinality(m,t,mode)
            visits+=1;total+=c
            steps.append((t,b,c,d))
        elif z[0]=='C':
            key,p,hits=map(int,z[1:]);assert key not in orbits
            orbits[key]=p,hits
        else:raise ValueError(z)
    lo,d,used=map(int,r[4:7])
    assert ub==d and (not truth or lo<=truth[0]<=d)
    if r[1]=='timeout':
        assert used>=total and not orbits and lo<=min(ub,order[visits][2])
        return dict(solved=0,upper=d,lower=lo,work=used,seconds=float(r[8]),witnesses=events),{},steps
    assert lo==d and len(lines)>=3 and visits>=1 and used==total
    assert all(y>d-1+counting for _,_,y in order[visits:])
    a,orb,passes=map(int,r[9:12])
    assert a==sum(y[0]for y in orbits.values())and orb==len(orbits)
    assert bool(a)==bool(counting)
    words=set()
    for key,(p,hits)in orbits.items():
        ys={rotate(key,m,i)for i in range(m)}
        assert len(ys)==p and min(ys)==key and m%p==0
        actual=0
        for y in ys:
            x=lift(y,g)
            assert x not in words and x.bit_count()==d
            assert not any((x&z).bit_count()%2 for z in h)
            words.add(x)
            blocks=[(x>>(i*m))&mask for i in (reversed(range(l))if rev else range(l))]
            v=min(blocks,key=int.bit_count);t=v.bit_count()
            actual+=fits(v,m,t,mode,stride)
        assert actual==hits>0,(key,hits,actual)
    assert len(words)==a
    if truth:
        assert truth[0]==d
        if counting and truth[1]!=None:assert words==truth[1]
    if verbose:print(n,m,d,a,orb,used,round(float(r[8]),5),flush=True)
    return dict(solved=1,lower=lo,upper=d,work=used,seconds=float(r[8]),witnesses=events,num=a,orbits=orb),orbits,steps
def cases():
    gen=random.Random(934856)
    for i in range(180):
        l=gen.randint(2,6);m=gen.randint(2,16);n=m*l
        blocks=[1]
        for j in range(1,l):
            while True:
                x=gen.getrandbits(m)
                if rank(rotate(x,m,k)for k in range(m))==m:break
            blocks.append(x)
        g=[sum(rotate(x,m,k)<<(m*j)for j,x in enumerate(blocks))for k in range(m)]
        h=check_from_gen(n,g)
        gen.shuffle(h)
        for t in range(3*len(h)):
            a,b=gen.sample(range(len(h)),2);h[a]^=h[b]
        yield i,n,g,h
def small(exe="build/blockwave"):
    runs=words=tests=cnt=tiny=0
    with tempfile.TemporaryDirectory(dir='build')as tmp:
        path=Path(tmp)/'H'
        for i,n,g,h in cases():
            truth=brute(g);words+=(1<<len(g))-1;path.write_bytes(rawtext(n,h));m=len(g)
            for s in [(2,v,3,cnt,1 if cnt else m-1,v%2)for v in range(4)for cnt in range(2)]:
                raw=subprocess.check_output([exe,str(path),*map(str,s),str(i+3),'10','0'],text=True)
                a,orbits,steps=verify(n,g,h,raw,s,truth)
                assert a['solved'];runs+=1;tests+=a['work'];cnt+=a['num'];tiny+=sum(p<m for p,_ in orbits.values())
    print('exhaustive',i+1,words,'runs',runs,'tests',tests,'verified minimum words',cnt,'short orbits',tiny)
def public():
    for n in NAMES:
        g,d=generator(n);raw=Path('logs',f'gsi{n}-first.log').read_text()
        h=gen(Path('inputs',f'kumar{n}.txt').read_bytes())[1]
        r,orbits,steps=verify(n,g,h,raw,(2,2,3,1,1,0),(d,None),True)
        assert r['solved'] and r['num']==PREV.get(n,r['num'])
if __name__=="__main__":
    import sys
    if len(sys.argv)>1:small(*sys.argv[1:])
    else:public()
