from suiteplan import *
from prepare import canonical,digest
from launch import make
from random import Random
def present(label,i,n,h,family,extra,seed,**kw):
    rng=Random(seed);rows=list(h)
    for _ in range(extra):rows.append(rng.getrandbits(n))
    # Keep coordinate correspondence for a paired diagnostic on direct inputs.
    # This file is ineligible as solver input on a hidden trial.
    origin=rows.copy()
    for _ in range(len(rows)*24):
        x,y=rng.sample(range(len(rows)),2);rows[x]^=rows[y]
    def dump(A):return ''.join(f"{r:0{n}b}"[::-1]+"\n" for r in A).encode()
    data=dump(rows);old=dump(origin)
    length,r,hsh=canonical(data)
    assert r>80 and length==n and 50<n-r<=800
    name=label+f'{i:03d}'
    for d,tag in ((data,'inputs'),(old,'shown')):
        Path(tag).mkdir(exist_ok=True)
        p=Path(tag,name+'.txt')
        if p.exists():assert d==p.read_bytes()
        else:p.write_bytes(d)
    return dict(id=name,n=n,k=n-r,r=r,stage=label,family=family,seed=seed,params=dict(extra=extra,shown=digest(old),**kw),
                sha256=digest(data),rref_sha256=hsh,target=None,target_kind='unlabeled')
def design():
    d=dict(direct=suite(1),old=U,prior=suite(11),prior2=suite(11,walk=R),
           plus=suite(31,32,12,65),exact=suite(13,32,12,65),independent=suite(61,32,12,65),
           narrow=suite(93,32,12,65),lock=suite(5,32,12,65),plain=suite(29,32,12,65,local='none'),
           forced=suite(21,32,12,65),off=suite(29,32,12,65,walk=R),log=suite(29,32,12,65,walk=A))
    for f in (10,12,14):
        for r in (8,20,32,64):
            d[f'p{f}_{r}']=suite(29,r,f,65)
    for g in (40,80,92):
        d[f'q{g}']=suite(29,32,12,g)
    assert len(set(d.values()))==len(d)
    return d
def build():
    label='veildev';Y=[]
    for i,x in enumerate(json.load(open("folddev.json"))):
        h=[int(q[::-1],2)for q in Path('inputs',x['id']+'.txt').read_text().splitlines()]
        v=present(label,i,x["n"],h,x['family'],[0,0,19,44][(i%10+i//10)%4],17128215+i,J=x['J'],L=x['L'],source=x['id'])
        Y.append(v)
    assert len({x['rref_sha256']for x in Y})==len(Y)
    Path(label+'.json').write_text(json.dumps(Y,indent=2)+'\n')
    d=design()
    make(label,[x['id']for x in Y],[81164378,81164379],list(d.values()),1.2,41054687)
if __name__=="__main__":build()
