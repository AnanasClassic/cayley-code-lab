"""Cross-check packed native features with literal legal syndrome completions."""
from learning import *
def verify():
    _,cols,_=matrix();feat=Completion(cols);rng=random.Random(92157)
    for a in range(100,200):
        states=[0,cols[a],cols[rng.randrange(100)],rng.getrandbits(100)]
        actual=feat(pack(states),a)
        for s,row in zip(states,actual):
            ds=sorted(1+(s^col).bit_count() for j,col in enumerate(cols[100:],100) if j!=a)
            best=ds[0];w=s.bit_count()
            expected=[w,best,ds[1],ds.count(best),sum(d<=best+2 for d in ds),sum(d<=best+4 for d in ds),min(best,w)]
            assert row.tolist()==expected
    print('400 direct feature comparisons passed.')
if __name__=='__main__':verify()
