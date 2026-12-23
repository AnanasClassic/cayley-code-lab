"""The original selection and mutation receive the C++ engine's raw random numbers.

Independently transform the stream into its public API calls. Compare all
selected, mutated and scored permutations, not only the final minimum.
"""
from pathlib import Path
import math,subprocess,hashlib
import numpy as np
import qdist_core as q

class Replay:
    def __init__(self,src):self.src=iter(src);self.count=0
    def draw(self):
        self.count+=1
        return next(self.src)
    def below(self,m):
        while True:
            product=(self.draw()>>32)*m
            if product%(1<<32)>=(1<<32)%m:return product>>32
    def permutation(self,n):
        v=list(range(n))
        for i in range(n-1,0,-1):
            j=self.below(i+1);v[i],v[j]=v[j],v[i]
        return np.array(v)
    def normal(self):
        while True:
            x,y=[(self.draw()//2048)/2**52-1 for _ in range(2)]
            s=x*x+y*y
            if 0<s<1:return x*math.sqrt(-2*math.log(s)/s)
    def choice(self,a,size):return np.array([a[self.below(len(a))]for _ in range(size)])

def check(p,method,seed,exe):
    mode={'QDistEvol':'inc','QDistRndMW':'rnd'}[method]
    b=subprocess.check_output([exe,p,mode,str(seed),'0','0','10000'])
    lines=b.splitlines()
    rng=Replay([int(v[2:])for v in lines if v.startswith(b'D ')])
    pop=iter([x for x in lines if x.startswith(b'P ')])
    nperm=0
    H=np.array([list(r) for r in Path(p).read_bytes().splitlines()],dtype=np.uint8)-48
    core=q.permMinRowsK;oldgen=q.np.random.default_rng
    def verify(z,L,tB,ix):
        nonlocal nperm
        record=np.fromstring(next(pop)[2:].decode(),dtype=np.int64,sep=' ')
        assert np.array_equal(ix,record[2:]),(p,method,nperm,ix[:8],record[2:10])
        w,mins,weights,piv=core(z,L,tB,ix)
        assert w==record[0] and int(weights.sum())==record[1]
        nperm+=1
        return w,mins,weights,piv
    q.permMinRowsK=verify;q.np.random.default_rng=lambda s:rng
    try:
        val=q.QDistEvol(H,None,params=dict(method=method,genCount=100,iterCount=10000,offspring=10,sMut=.2,pMutScale=50,swapPivot=1,tabuLength=0,GF4blockRep=2,regroupPerm=1),seed=seed)
    finally:q.permMinRowsK=core;q.np.random.default_rng=oldgen
    end=[x for x in lines if x.startswith(b'C ')][-1]
    assert int(end.split()[3])==int(val[0]) and nperm==10000
    assert next(pop,None) is None and next(rng.src,None) is None
    h=hashlib.sha256()
    for x in lines:
        if x[:2]in (b'D ',b'P '):h.update(x+b'\n')
    print(p,method,seed,nperm,rng.count,int(val[0]),h.hexdigest(),flush=True)
if __name__=='__main__':
    for j,f in enumerate(['ghcheck/H/CT_21.txt','ghcheck/H/CT_63.txt','inputs/common480000.txt','inputs/common484500.txt']):
        for m in ['QDistEvol','QDistRndMW']:check(f,m,965381+j,'build/permevodraw')
