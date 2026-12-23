"""Fixed search grids for symmetric tuning. Independent tests are defined after training."""
from pano_plan import *
def mat(g,b,t,q=0,p=0,s=2,h=0,f=0,r=100,x=4):
    return '-'.join(map(str,['m',g,b,t,q,p,s,h,f,r,x]))
S0=mat(3,48,14,s=0,h=1,f=1)
SP=mat(3,48,14,s=0,h=1)
SF=mat(3,48,14,s=0)
L0=mat(4,64,20,1,1,1)
LF=mat(4,64,20,1,1,1,f=1)
DENSE=['dense','bernoulli','planted','even','self-dual','circulant','qc-dense','BCH-short','RM-punctured','repeated']
def grid(q):
    # fixed direct-address versus cyclic replacement rules
    return [mat(g,b,t,q,q,s=0 if b==48 and not q else 1,h=int(b==48),r=r)for g in [3,4,5,6]
            for b in [48,64]for t in ([12,14,16]if b==48 else [18,20,22])for r in [50,100,200]]
if __name__=='__main__':
    group=json.load(open('pano.json'))
    dev=[o for o in group if o['family']in DENSE and int(o['id'][-3:]) in (3,7,10,14,19,23)]
    assert len(dev)==60
    ms=grid(0)+grid(1)
    assert SP in ms and L0 in ms and len(set(ms))==144
    Path('matchdev.json').write_text(json.dumps(dev,indent=2)+'\n')
    make('matchdev',[o['id']for o in dev],[454921,454922],ms,1.15,38593857)
