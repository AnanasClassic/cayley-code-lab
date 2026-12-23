"""Independent short regression set for every engine used in the time panel."""
import random,sys,itertools
import captest,cutcheck,clockcases,flatdistance as f,passcheck as pc
import tiermeet as t
import cutsolve as o
def run(profiles,cut):
    rng=random.Random(582758);calls=skipped=0
    for i in range(90):
        n=1+i%15
        H=[list(f.ones(rng.randrange(1<<n)))for j in range(rng.randint(0,n+2))]
        k,d=pc.brute(n,H)
        for method in ('best-radius','memory','shared'):
            r=t.solve(n,H,policy=method,colors=rng.choice(((1,1),(2,1),(2,2))),power=8,maximum=n,exe=profiles)
            assert r['k']==k and r['exact'] and r['weight']==d
            calls+=1
    print('full enumeration',calls,flush=True)
    total=0;extra=0
    for i in range(18):
        n,H,b,_=clockcases.make(695523971+i,3+i%3,14,15,4)
        d=None
        for pol in ('memory','shared','best-radius'):
            r=t.solve(n,H,policy=pol,colors=(2,2),power=9,maximum=12,provided=b,exe=profiles)
            assert r['exact'] and r['emitted']==r['queries']
            if d is None:d=r['weight']
            else:assert r['weight']==d
            total+=r['passes']
        for m in o.MODES:
            r=o.solve(n,H,method=m,power=9,maximum=12,provided=b,exe=cut)
            assert r['exact'] and d==r['weight']
            extra+=r['passes']
    print('matched layers',i+1,total,extra,flush=True)
    captest.brute()
    cutcheck.full(cut)
if __name__=='__main__':run(*sys.argv[1:])
