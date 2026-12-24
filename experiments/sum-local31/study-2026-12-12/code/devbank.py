"""Independent shapes for an open development benchmark. Does not read search outcomes."""
from pathlib import Path
import random,json,hashlib,collections,sys
import panels as p, diverse as d, matcases as m
from prepare import canonical,digest
from web171plan import freeze
def bank(label,extra=()):
    file=Path('docs/'+label.upper()+'-bank.json')
    if file.exists():return set(map(tuple,json.loads(file.read_bytes())['shapes']))
    manifests={};a=set()
    for path in sorted(Path('.').glob('*.json')):
        if path.stem==label:continue
        rows=json.loads(path.read_bytes())
        assert isinstance(rows,list) and rows and isinstance(rows[0],dict),path
        for x in rows:
            if 'k'in x:a.add((x['n'],x['k']))
            else:
                assert 'dim'in x
                a.update(((x['n'],x['dim']),(x['n'],x['n']-x['dim'])))
        manifests[path.stem]=[digest(path.read_bytes()),len(rows)]
    a.update(extra)
    print('bank',file,len(manifests),len(a))
    freeze(file,dict(manifests=manifests,shapes=sorted(a)))
    return a
def make(g,i,seed):
    r=random.Random(seed)
    n=r.randrange(311,494) if i%2==0 else r.randrange(420,589)
    rate=[.43,.56,.63,.36,.53,.45][i%6]
    k=round(n*rate);extra={};mix=False
    if g in m.STANDARD:
        b=r.randrange(238,305)if i%2==0 else r.randrange(330,426)
        return m.case(g,b,round(100*rate),seed)
    if g in d.LEGACY:
        return p.create(g,(i+seed)%6,n,k,r,True)
    if g in d.LOCAL:
        l=d.local
        return (l.more if g in l.extra else l.case)(g,n,k,[.27,.45,.75,.66,.54,.81][i%6],seed)
    if g=='long-dense':
        n=r.randrange(603,842);k=round(n*[.43,.54,.58,.41][i%4])
        h=p.random_rows(n,k,r)
    elif g in ['small-rate','large-rate']:
        n+=51;rate=(r.uniform(.18,.28)if g=='small-rate'else r.uniform(.665,.764))
        h=p.random_rows(n,round(rate*n),r)
    elif g=='field-image':
        z=r.randrange(89,156);h=d.field(r,z,round(z*(1-rate)));n=4*z;mix=True
    elif g=='accumulate':
        n,h=d.accum(r,r.randrange(109,251))
    elif g=='coupled':
        n,h=d.sections(r,r.randrange(27,52),r.randrange(5,9))
    elif g=='high-degree':
        j,l=r.choice([(5,10),(6,10),(6,11),(7,11),(5,9),(7,12)])
        z=r.randrange(36,74);n=l*z
        raw=d.graph(j,l,z,'switched',seed)
        h=[int(q[::-1],2)for q in raw.splitlines()];extra.update(j=j,l=l,z=z)
    elif g=='sparse-dense':
        j,l=r.choice([(3,6),(4,7),(4,9),(3,7),(5,9),(5,11)])
        z=r.randrange(41,77);n=l*z
        u=r.choice(['switched','rows','strong'])
        raw=d.modify(j,l,z,u,seed)[0]
        h=[int(q[::-1],2)for q in raw.splitlines()]
        v=round(n*(.03+.04*(i%2)))
        h.extend(r.getrandbits(n)for _ in range(v));mix=True;extra.update(j=j,l=l,z=z,extra=v,source=u)
    elif g=='product':
        a=r.randrange(17,25);b=r.randrange(19,27)
        n,h,extra=d.product(r,a,b,min(16,a-r.randrange(6,10)),min(16,b-r.randrange(7,11)));mix=True
    elif g=='concatenated':
        n,h=d.concat(r,r.randrange(46,111),r.uniform(.52,.81));mix=True
    elif g=='tail-biting':
        z=r.randrange(157,353);n=2*z
        degree=6+i%6
        shifts=[0]+r.sample(range(1,19),degree-1)
        h=[(1<<(z+j))|sum(1<<((j+t)%z)for t in shifts)for j in range(z)]
        extra['shifts']=shifts
    elif g=='graphic':
        n,h,b=d.graph_code(r,r.randrange(106,202),3+i%2);extra['exact']=b
    else:raise KeyError(g)
    return p.rawtext(n,p.scramble(n,h,r,mix)),extra
def admit(label,deny,ids,name,index,base,f,e,tag):
    for attempt in range(400):
        seed=base+attempt
        raw,meta=f(name,index,seed)
        n,r,s=canonical(raw);k=n-r
        if not(260<=n<=1000 and 80<=r<=875 and 42<=k<=490):continue
        if (n,k)in deny:continue
        deny.add((n,k));assert s not in ids;ids.add(s)
        ref=Path('inputs',tag+'.txt')
        if ref.exists():assert raw==ref.read_bytes()
        else:ref.write_bytes(raw)
        assert not any('target' in a for a in meta.keys())
        return dict(id=tag,stage=label,family=name,n=n,k=k,r=r,seed=seed,block=e,rep=index,attempt=attempt,
                    sha256=digest(raw),rref_sha256=s)
    raise RuntimeError((name,index))
def build(label='common48'):
    base=78564612;deny=bank(label);ids=set();rows=[]
    for i,g in enumerate(d.ALL+list(m.STANDARD)):
        for j in range(4):
            h=admit(label,deny,ids,g,j,base+i*10000+500*j,make,'local16' if g in m.STANDARD else 'general32',f'{label}{i:02d}{j:02d}')
            rows.append(h)
        print(i,g,'ok',[(h['n'],h['k'],h['attempt'])for h in rows[-4:]],flush=True)
    assert len({x['family']for x in rows})==48
    print(freeze(Path(label+'.json'),rows))
if __name__=='__main__':build()

