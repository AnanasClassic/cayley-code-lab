"""Exhaustive objective comparison plus alignment of the two C++ enumerators."""
import math,random,sys,itertools
from caplayer import Layer,orient
import twoweight as tw
import tiermeet as t
import flatdistance as f
import passcheck as pc
import clockcases
def brute(n=240):
    rng=random.Random(9217455)
    tested=count=better=0
    while tested<n:
        D=rng.randint(2,7)
        a=tuple(tuple(rng.randint(2,6)for i in range(rng.randint(0,4)))for j in range(rng.randint(1,2)))
        b=tuple(rng.randint(0,6)for i in range(rng.randint(1,2)))
        p=Layer(a,b,D)
        if not (p.all and len(p.items)<=12):continue
        cap=rng.randint(1,11)
        z=p.optimize(cap,0)
        first=p.extension(0,0)
        assert z['exact']
        required=set(p.keys(p.all))
        def cost(mask):
            q=p.sizes(mask);t=0
            for i in range(D//2+1):
                u,v=q[i],q[D-i]
                if not min(u,v):continue
                if 2*i==D:
                    w=sum(u-j for j in range(0,u,cap))
                else:
                    w=min(u+math.ceil(u/cap)*v,v+math.ceil(v/cap)*u)
                t+=w
            return t
        assert z['queries']==cost(z['mask'])
        better+=int(z['queries']<cost(first['mask']))
        for S in range(1<<len(p.items)):
            count+=1
            if cost(S)>=z['queries']:continue
            R=p.keys(S)
            assert not required.issubset({tw.plus(i,j)for i in R for j in R}),(a,b,D,cap,S,z)
        tested+=1
    print('exact objectives',tested,count,'improved',better,flush=True)
def compare(left,right):
    rng=random.Random(1785192);passes=emitted=skips=0
    for i in range(54):
        p,B,s,L=(rng.choice((3,4,5)),rng.choice((12,17,20)),rng.choice((14,17,20)),rng.choice((3,6,9)))
        n,H,blocks,T=clockcases.make(695523971+i,p,B,s,L)
        col=rng.choice(((1,1),(2,1),(2,2),(1,2)))
        res=[t.solve(n,H,policy='memory',colors=col,exe=exe,power=8,nodes=200,maximum=12)for exe in (left,right)]
        A,B=res
        for key in ('support','weight','lower','peak','queries','exact','passes'):assert A[key]==B[key],(i,key,A[key],B[key])
        assert A['exact'] and B['emitted']==B['queries'] and A['emitted']>=B['emitted']
        assert A['weight']==t.solve(n,H,policy='radius',exe=right,power=13,maximum=12)['weight']
        passes+=A['passes'];emitted+=B['emitted'];skips+=A['emitted']-B['emitted']
    print('paired streams',i+1,passes,emitted,'saved',skips,flush=True)
    for i in range(168):
        n=1+i%16
        H=[list(f.ones(rng.randrange(1<<n)))for j in range(rng.randint(0,n+2))]
        k,d=pc.brute(n,H)
        r=t.solve(n,H,policy='memory',exe=right,power=8,nodes=10,maximum=n,colors=(2,2))
        assert r['k']==k and r['exact'] and d==r['weight']
    print('brute distances',i+1,flush=True)
if __name__=='__main__':
    brute()
    if len(sys.argv)>1:compare(*sys.argv[1:])
