from pathlib import Path
import math,itertools,random,sys,csv
import flatdistance as f,passcheck as pc
import tiermeet as t
import clockcases
def check(exe,N=15):
    rng=random.Random(484817)
    cases=test=0
    for n in range(1,16):
        for run in range(N):
            H=[list(f.ones(rng.randrange(1<<n)))for i in range(rng.randint(0,n+2))]
            k,d=pc.brute(n,H);cases+=1
            for b in ('radius','shared','half','choose'):
                p=t.solve(n,H,rank=rng.randint(1,8),maximum=n,colors=rng.choice(((1,1),(2,1),(1,2),(2,2))),
                    strategy=rng.choice(('basis-rank','basis-random','empty','basis-reverse','basis-cyclic')),
                    policy=b,exe=exe,power=8,nodes=rng.choice((1,10,500)))
                assert p['k']==k and p['exact'] and p['weight']==d
                test+=1
    print('tiny brute',cases,test,flush=True)
    total=matches=trials=0
    for x in range(42):
        p,B,s,L=(rng.choice((3,4,5)),rng.choice((13,17,21)),rng.choice((7,13,16)),rng.choice((2,6,9)))
        n,H,blocks,T=clockcases.make(695523971+x,p,B,s,L)
        solutions=[]
        for power,policy in ((8,'radius'),(8,'shared'),(9,'half'),(14,'shared'),(18,'choose')):
            z=t.solve(n,H,policy=policy,exe=exe,power=power,nodes=200,maximum=12)
            assert z['exact']and z['peak']<=(1<<power)*7//10
            total+=z['passes'];matches+=sum(len(a.get('batches',[]))for a in z['stages'])
            trials+=1;solutions.append(z['weight'])
        assert len(set(solutions))==1
    print('matched layers',trials,'passes',total,'batches',matches,flush=True)
if __name__=='__main__':check(*sys.argv[1:])
