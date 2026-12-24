"""Synthetic sparse matrices. No word supports, shifts, dimensions or d passed separately."""
import json,sys,random,itertools
from pathlib import Path
from prepare import write_case,canonical
from make_exact import lifted
from test_exact import simple
def graph(J,L,z,kind,seed):
    rng=random.Random(seed);n=L*z
    if kind=='QC':
        for _ in range(500):
            E=[[0]*L]
            for t in range(8000):
                e=[0]+rng.sample(range(1,z),L-1)
                if simple(E+[e],z):E.append(e)
                if len(E)==J:break
            if len(E)==J:return lifted(E,z)
        raise ValueError((J,L,z))
    mat=[];neighbors=[set()for _ in range(n)]
    for j in range(J):
        for retry in range(200):
            order=list(range(n));rng.shuffle(order)
            groups=[set(order[i:i+L])for i in range(0,n,L)]
            for fix in range(1500):
                val=next(((r,min(row & neighbors[v]),v) for r,row in enumerate(groups) for v in sorted(row) if row & neighbors[v]),None)
                if val is None:break
                r,v,y=val
                if rng.randrange(2):v=y
                for _ in range(200):
                    t=rng.randrange(z)
                    if t==r or groups[t]&neighbors[v]:continue
                    w=rng.choice(sorted(groups[t]))
                    if (groups[r]-{v})&neighbors[w]:continue
                    groups[t].remove(w);groups[t].add(v)
                    groups[r].remove(v);groups[r].add(w)
                    break
                else:break
            if val is None:break
        else:raise ValueError((J,L,z,seed))
        for row in groups:
            mat.append(row)
            for i in row:neighbors[i].update(row-{i})
    if kind=='switched':
        for _ in range(15*J*n):
            a,b=rng.sample(mat,2);v=rng.choice(sorted(a));w=rng.choice(sorted(b))
            if a&b:continue
            u=a-{v};t=b-{w}
            if ((neighbors[v]-u)&t) or ((neighbors[w]-t)&u):continue
            for i in u:
                neighbors[i].remove(v);neighbors[i].add(w)
            for i in t:
                neighbors[i].remove(w);neighbors[i].add(v)
            neighbors[v]=(neighbors[v]-u)|t
            neighbors[w]=(neighbors[w]-t)|u
            a.remove(v);a.add(w);b.remove(w);b.add(v)
    else:assert kind=='layered'
    return ''.join(''.join('1' if j in a else '0' for j in range(n))+'\n' for a in mat).encode()
def audit(a,J,L,z):
    rows=a.splitlines();n=L*z
    assert len(rows)==J*z and all(len(r)==n and r.count(b'1')==L for r in rows)
    assert all(sum(x==49 for x in c)==J for c in zip(*rows))
    masks=[int(v,2)for v in rows]
    assert all((m&h).bit_count()<=1 for i,m in enumerate(masks)for h in masks[:i])
def stage(group,grid,first):
    file=Path(group+'.json');data=[]
    prev=set(v['rref_sha256']for f in [Path('manifest.json'),Path('qc/extra.json'),*Path().glob('sp*.json')] if f.exists() and f!=file for v in json.loads(f.read_text()) if 'rref_sha256'in v)
    prev.update(v['rref']for f in ('qc/manifest.json','qc/extra.json')for v in json.load(open(f)))
    for i,(J,L,z,kind) in enumerate(grid):
        seed=first+i
        h=graph(J,L,z,kind,seed)
        audit(h,J,L,z)
        name=group+f'{i:03d}'
        write_case(data,name,h,group,kind,seed,None,'unlabeled')
        a=data[-1];a.update(J=J,L=L,z=z)
        assert a['rref_sha256']not in prev and 64<=a['n']-a['k']<=512
        print(name,J,L,z,kind,a['n'],a['k'],flush=True)
    file.write_text(json.dumps(data,indent=2)+'\n')
    return [v['id']for v in data]
def pilot():
    from launch import make
    groups=[(3,6,79),(4,8,47),(4,8,67),(4,8,83),(4,10,61),(5,10,67)]
    grid=[(J,L,z,k)for J,L,z in groups for k in ('QC','layered','switched')]
    names=stage('spdev',grid,41590200)
    params=[(0,0,12),(0,0,24),(25,0,24),(50,0,24),(75,0,24),(100,0,24),(125,0,24),(150,0,24),(100,2,24),(50,2,24),(100,1,24),(50,3,24),(75,0,72),(100,0,72),(75,0,8),(75,6,24)]
    choices=[f'td-{b}-{o}-{p}-0-13-50-2048' for b,o,p in params]+['sd-0-14-4-50-0','rw1','rwAuto','QDistEvol','QDistRndMW','sa-0-15-4-50-0']
    make('spdev',names,range(76107121,76107124),choices,2,8714137)
if __name__=="__main__":pilot()
