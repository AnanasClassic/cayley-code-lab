"""Independent irregular ensembles. Changes to marginals preserve incidence counts."""
from pathlib import Path
from random import Random
from collections import Counter
import json
from regular import graph
from prepare import write_case
from launch import make
from spdesign import S
def modify(J,L,z,kind,seed):
    if kind=='short':
        n=z*L
        rng=Random(seed+1941)
        M=[]
        for _ in range(J):
            order=list(range(n));rng.shuffle(order)
            M.extend(set(order[j:j+L])for j in range(0,n,L))
    else:
        H=graph(J,L,z,'switched',seed)
        M=[{i for i,t in enumerate(row)if t==49}for row in H.splitlines()]
        n=len(H.splitlines()[0])
    def transpose(mat,n):
        out=[set()for _ in range(n)]
        for j,r in enumerate(mat):
            for i in r:out[i].add(j)
        return out
    def shift(mat,n,amount,marginal,offset):
        inc=transpose(mat,n);rng=Random(seed+offset)
        order=list(range(len(mat)));rng.shuffle(order)
        t=int(marginal*len(order))
        for j in range(t):
            a=order[j];b=order[j+t]
            for k in range(amount):
                candidates=sorted(i for i in mat[a]-mat[b] if all((inc[i]&inc[y])<={a} for y in mat[b]))
                if not candidates:break
                q=rng.choice(candidates);mat[a].remove(q);mat[b].add(q)
                inc[q].remove(a);inc[q].add(b)
        return inc
    if kind in ('rows','both','strong'):
        shift(M,n,2,.38,61452)
    if kind in ('cols','both','strong','tails','mild'):
        trans=transpose(M,n)
        M=shift(trans,len(M),min(2,J-2) if kind in ('strong','tails') else 1,.16 if kind=='mild'else .36,2733)
    assert sum(map(len,M))==J*n
    nr=[len(r)for r in M];nc=[len(r)for r in transpose(M,n)]
    assert min(nr)>=2 and min(nc)>=2
    checks=[sum(1<<j for j in a)for a in M]
    four=sum(m*(m-1)//2 for i,x in enumerate(checks) for y in checks[:i] if (m:=(x&y).bit_count())>1)
    if kind!='short':assert not four
    return ''.join(f"{r:0{n}b}"[::-1]+"\n" for r in checks).encode(),dict(rows=dict(Counter(nr)),cols=dict(Counter(nc)),four=four)
def prepare(label,grid,first):
    dest=Path(label+'.json')
    prev=set(v['rref_sha256']for f in [Path('manifest.json'),*Path().glob('sp*.json'),*Path().glob('mix*.json')] if f.exists() and f!=dest for v in json.loads(f.read_text()) if 'rref_sha256'in v)
    data=[]
    for i,(J,L,z,kind) in enumerate(grid):
        seed=first+i
        H,counts=modify(J,L,z,kind,seed)
        write_case(data,label+f'{i:03d}',H,label,kind,seed,None,'unlabeled')
        v=data[-1];v.update(J=J,L=L,z=z,**counts)
        assert v['rref_sha256']not in prev and 64<=v['n']-v['k']<=1024
        prev.add(v['rref_sha256'])
    dest.write_text(json.dumps(data,indent=2)+'\n')
    return [v['id']for v in data]
def mixed(b=75,c=100,l=0,s=128,f=1,t=12,r=2048,y=0,g='a'):
    return f'm{g}-{b}-{c}-{l}-{s}-{f}-{t}-{r}-{y}'
def run():
    grid=[(j,k,z,f)for j,k,z in [(3,6,109),(4,6,79),(4,8,79),(5,10,71)]for f in ('switched','short','mild','cols','rows','both','tails','strong')]
    names=prepare('mixdev',grid,734491144)
    a=[S,'i-4-10-0-0','i-10-10-1-32',mixed(b=0,c=0),mixed(c=0)]
    a+=[mixed(c=c)for c in [50,100,125,150]]
    a+=[mixed(l=l)for l in [40,80,120,160,240,320,500]]
    a+=[mixed(b=90,l=l,s=224) for l in [0,150,300]]
    a+=[mixed(l=150,t=10,g='d'),mixed(c=0,y=1),mixed(l=150,y=2),mixed(l=150,y=3),mixed(l=150,y=4),mixed(l=300,y=5)]
    make('mixdev',names,range(54810128,54810131),a,2,414862)
if __name__=="__main__":run()
