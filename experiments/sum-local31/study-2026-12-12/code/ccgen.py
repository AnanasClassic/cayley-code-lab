from pathlib import Path
import json,hashlib
# Recover the systematic generator from H using the last four column blocks as pivots.
from recognize import rref
def gen(raw):
    a=raw.splitlines();n=len(a[0]);k=n//2;z=n//8
    b=rref([int((x[k:]+x[:k])[::-1],2)for x in a])
    assert len(b)==k and all((v&-v)==1<<j for j,v in enumerate(b))
    h=[int(x[::-1],2) for x in a]
    assert all(v.bit_count()%2==1 for v in zipcols(a))
    g=[]
    for j in range(k):
        x=(1<<j)|sum(1<<(k+s)for s,value in enumerate(b)if value>>(k+j)&1)
        assert not any((x&u).bit_count()%2 for u in h)
        g.append(x)
    rows=[]
    for l in range(0,k,z):
        y=f'{g[l]>>k:0{k}b}'[::-1]
        rows.append(f'{int(y,2):0{k//4}X}')
        for t in range(z):
            word=''.join(a[-t:]+a[:-t] for s in range(0,k,z)for a in [y[s:s+z]])
            assert word==f'{g[l+t]>>k:0{k}b}'[::-1]
    return g,''.join(rows)
def zipcols(a):
    for col in zip(*a):yield sum(1<<j for j,v in enumerate(col)if v==49)
def vectors():
    for t in range(40,43):
        g,y=gen(Path(f'inputs/ext0{t}.txt').read_bytes())
        print(len(g),y[:16],hashlib.sha256(bytes.fromhex(y)).hexdigest())
if __name__=="__main__":vectors()
