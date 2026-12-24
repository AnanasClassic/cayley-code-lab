"""Pairs with the same code and coordinate order, different check basis."""
from spdesign import GRID,P,S,C,names
from regular import graph,audit
from prepare import digest,canonical
from recognize import parse,serialize,rref
from launch import make
from pathlib import Path
import random,json,sys
R='recovered'
Q='random-pivots'
A='sparse-input'
U='recovered-neutral'
H='dense-input'
def make_pair(i,J,L,z,kind,seed):
    a=graph(J,L,z,kind,seed)
    audit(a,J,L,z)
    rng=random.Random(seed+1_000_000_000)
    n,h=parse(a.decode())
    pos=list(range(n));rng.shuffle(pos)
    v=[sum(1<<pos[i]for i in range(n)if w>>i&1)for w in h]
    rng.shuffle(v)
    clear=serialize(n,v).encode()
    c=canonical(clear)
    b=list(rref(v))
    for j in range(len(b)*24):
        u,t=rng.sample(range(len(b)),2)
        b[u]^=b[t]
    rng.shuffle(b)
    dense=serialize(n,b).encode()
    assert c==canonical(dense)
    name='hidden'+f'{i:03d}'
    Path('inputs',name+'-raw.txt').write_bytes(clear)
    Path('inputs',name+'.txt').write_bytes(dense)
    return dict(id=name,stage='hidden',family=kind,n=n,k=n-len(b),rows=len(b),
        density=dense.count(b'1')/n/len(b),target=None,target_kind='unlabeled',sha256=digest(dense),
        rref_sha256=c[2],raw_sha256=digest(clear),source=seed,J=J,L=L,z=z)
def main():
    all0=[]
    prev=set(v['rref_sha256']for f in [Path('manifest.json'),*Path().glob('sp*.json')]for v in json.loads(f.read_text()))
    for i,(J,L,z,kind) in enumerate(GRID):
        d=make_pair(i,J,L,z,kind,713014003+i)
        assert d['rref_sha256'] not in prev
        prev.add(d['rref_sha256']);all0.append(d)
    Path('hidden.json').write_text(json.dumps(all0,indent=2)+'\n')
    print(len(all0),'matrices and masks',min(d['density']for d in all0),max(d['density']for d in all0))
    make('hidden',names('hidden'),range(1722120,1722123),[R,Q,A,U,H],4,4519207)
if __name__=="__main__":main()
