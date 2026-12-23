"""New, disjoint row spaces. Save unmixed representations for oracle diagnostics."""
from veilplan import *
from energyplan import GROUPS,modify,graph,audit
from regular import lifted
SHAPES=[(3,6,71),(3,7,67),(4,7,83),(4,8,79),(4,10,71),
        (5,8,79),(5,10,67),(5,11,67),(6,10,73),(7,11,73)]
def example(J,L,z,g,seed):
    rng=Random(seed+1)
    if g=='QC':
        # Distinct multipliers over a prime field give pairwise injective shift differences.
        a=rng.sample(range(z),J);b=rng.sample(range(z),L)
        raw=lifted([[x*y%z for y in b]for x in a],z)
        audit(raw,J,L,z)
    elif g=='layered':
        raw=graph(J,L,z,g,seed);audit(raw,J,L,z)
    else:raw,_=modify(J,L,z,g,seed)
    perm=list(range(z*L));rng.shuffle(perm)
    return [sum(1<<perm[j]for j,w in enumerate(v)if w==49)for v in raw.splitlines()]
def build(label='veilhold'):
    prev=set()
    for f in Path('.').glob('*.json'):
        if f.stem==label:continue
        vs=json.loads(f.read_bytes())
        if type(vs)==list:
            for v in vs:
                if isinstance(v,dict):prev.add(v.get('rref_sha256',v.get('rref')))
    obj=[]
    for i,g in enumerate(GROUPS):
        for j,(J,L,z) in enumerate(SHAPES):
            for d in (0,3,8):
                seed=448892130+i*10000+j*100+d
                rows=example(J,L,z,g,seed);n=L*z
                x=present(label,len(obj),n,rows,g,round(d*n/100),seed+196811,J=J,L=L,z=z,pct=d,source=seed)
                assert x['rref_sha256'] not in prev
                prev.add(x['rref_sha256']);obj.append(x)
        print(g,len(obj),flush=True)
    Path(label+'.json').write_text(json.dumps(obj,indent=2)+'\n')
    for t in ('n','r','k'):
        print(t,min(v[t]for v in obj),max(v[t]for v in obj))
if __name__=="__main__":build()
