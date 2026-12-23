"""Independent bounded and exact checks of the common-list implementation."""
import sys,random,itertools,math,collections,json,csv
import packmeet as q,twoweight as tw
from pathlib import Path
import flatdistance as f,passcheck as pc
def check_brute(exe,N=32):
    rng=random.Random(938312444);cases=test=full=0
    for n in range(1,16):
        for run in range(N):
            H=[list(f.ones(rng.randrange(1<<n)))for i in range(rng.randint(0,n+2))]
            k,d=pc.brute(n,H);cases+=1
            for b in (0,rng.randrange(1,18)):
                p=q.solve(n,H,rank=rng.randint(1,8),limit=b,maximum=n,colors=rng.choice(((1,1),(2,1),(1,2),(2,2))),
                    strategy=rng.choice(('guided','random','empty','reverse','first')),policy=rng.choice(('radius','shared')),
                    exe=exe,validate=True)
                assert p['k']==k and (b or p['exact'])
                if k:
                    assert p['lower']<=d<=p['weight'],(H,d,p)
                    assert p['exact']==(p['lower']==p['weight'])
                test+=1;full+=p['exact']
    print('brute',cases,'runs',test,'closed',full,flush=True)
def exactprice():
    rng=random.Random(393901)
    checked=0;plans=0
    while checked<512:
        m=rng.randint(1,2)
        d=rng.randint(1,7)
        a=tuple(tuple(rng.randint(2,7)for i in range(rng.randint(0,4)))for j in range(m))
        b=tuple(rng.randint(0,6)for i in range(rng.randint(1,2)))
        q0=tw.Catalog(a,b,d)
        xs=q0.items
        if not 2<=len(xs)<=13:continue
        S=1|rng.randrange(1<<len(xs))&rng.randrange(1<<len(xs))
        r=q0.extension(S,0)
        assert r['exact']
        v=q0.total(r['mask'])
        allowed=[i for i in range(len(xs))if not S>>i&1]
        for J in range(1<<len(allowed)):
            h=S|sum(1<<i for t,i in enumerate(allowed)if J>>t&1)
            plans+=1
            if q0.total(h)>=v:continue
            R=q0.keys(h)
            sums={tw.plus(i,j)for i in R for j in R}
            assert not set(xs)<=sums
        checked+=1
    print('extension optimality',checked,'subsets',plans,flush=True)
def widthtest(exe):
    rng=random.Random(37357781)
    tested=0
    for k in (3,7,10):
        for r in (0,1,6,63,64,65,112,129,255,257,513):
            n=k+r
            # A code with two equal information columns is not required.
            # Use a fully independent small kernel, with a known weight-4 row.
            pats=[rng.getrandbits(k-1)<<1 for i in range(r)]
            for j in range(min(r,3)):pats[j]|=1
            H=[list(f.ones(h)) + [k+i]for i,h in enumerate(pats)]
            d=min(x.bit_count()+sum((x&y).bit_count()%2 for y in pats)for x in range(1,1<<k))
            res=q.solve(n,H,maximum=6,strategy='empty',policy='radius',exe=exe,validate=True,power=20)
            assert res['exact'] and d==res['weight']
            tested+=1
    print('residual ranks through 513',tested,flush=True)
def records(exe):
    rng=random.Random(292357756);tested=answers=0
    for t in range(96):
        m=rng.randrange(1,7)
        sizes=[rng.randrange(3,8)for _ in range(m)]
        s=rng.randint(0,10);n=s+sum(sizes)
        idx=rng.sample(range(n),n);q0=0;groups=[]
        for w in sizes:groups.append(idx[q0:q0+w]);q0+=w
        D=rng.randint(4,8)
        colors=rng.choice(((1,1),(2,1),(2,2)))
        v,a,b=q.split(n,groups,colors)
        plan=q.layout(a,b,D,rng.choice(('radius','shared')),0,5000)
        q.checklayout(a,b,D,plan)
        bits=rng.randint(5,18)
        C=[rng.getrandbits(bits)for i in range(n)]
        H=[[i for i,u in enumerate(C)if u>>j&1]for j in range(bits)]
        H+=groups
        g,k,_=f.generator(n,H)
        if not k:continue
        init=q.ic.systematic(g,k)
        data=q.stream(n,bits,C,v,a,D,init.bit_count(),0,20,0.,plan)
        z=q.subprocess.run([str(Path(exe).resolve())],input=data,capture_output=True,text=True,check=True)
        ans=q.verify(z.stdout,n,H,plan,init,0)
        # Compare with explicit Cartesian products and a separate mask-based algorithm.
        L=q.ic.Layers(n,H,groups)
        A={}
        d=min(D+1,init.bit_count())
        for j in range(q.ic.radii(D)[1]+1):
            for w,h in L.layer(j):
                if h in A:d=min(d,(A[h]^w).bit_count())
                else:A[h]=w
        assert ans['lower']<=d<=ans['weight']
        if d<=D:assert d==ans['weight'] and ans['exact']
        tested+=1;answers+=len(ans['events'])
    print('forced local groups',tested,'improvements',answers,flush=True)
if __name__=='__main__':
    exe=sys.argv[1]
    exactprice();records(exe);widthtest(exe);check_brute(exe)
