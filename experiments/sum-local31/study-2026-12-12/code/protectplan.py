from localholdplan import arms as previous,make,Path,json,methods
from localplan import label
from numstudy import d0
from mergepanel import fresh
import random,panels as p
from prepare import canonical,digest
types=('pairs','triple','five','mix','grid')
locations=(0,3,7,12,16,'wide','away','none')
def case(fam,level,rep,seed):
    rng=random.Random(seed)
    n=333+9*rep
    rate=[.46,.57,.64,.36,.53,.66,.42,.55,.63][rep]
    k=round(n*rate)
    q=round(k*[.62,.65,.82,.62,.86,.75,.49,.45,.9][rep]);v=0;local=[]
    if fam=='grid':
        m=5
        while v+m*m<=q:
            for i in range(m):local.extend([[v+m*i+j for j in range(m)],[v+m*j+i for j in range(m)]])
            v+=m*m
    else:
        while True:
            d={'pairs':1,'triple':2,'five':4}.get(fam,rng.choice([1,2,2,3,4,5]))
            if d+v>q:break
            local.append(list(range(v,v+d)));v+=d
    u=[sum(1<<j for j in indices)for indices in local]
    support=None;inweight=None;out=None;count=None
    if level=='none':h=p.random_rows(n,k,rng)
    else:
        w=d0(n,k)-4
        out=w if level=='away'else round(.66*w) if level=='wide'else level
        assert out<=w and out<=n-v
        outside=sum(1<<j for j in rng.sample(range(v,n),out))
        order=rng.sample(range(v),v)
        prefix=0;choices=[]
        for j in range(v+1):
            t=prefix.bit_count()+sum((prefix&a).bit_count()%2 for a in u)
            if t<=w-out:choices.append((t,j,prefix))
            if j<len(order):prefix|=1<<order[j]
        inweight,count,inside=max(choices)
        assert inweight+out>4
        support=outside|inside
        bit=support&-support
        while True:
            h=[rng.getrandbits(n)for _ in range(n-k)]
            h=[a^bit if (a&support).bit_count()%2 else a for a in h]
            if p.rank(h)==n-k:break
    for j,z in enumerate(u):
        h.append((1<<(n+j))|z)
        if support is not None and (z&support).bit_count()%2:support|=1<<(n+j)
    if support is not None:assert support.bit_count()==inweight+out and all((z&support).bit_count()%2==0 for z in h)
    data=p.rawtext(n+len(u),p.scramble(n+len(u),h,rng,True))
    return data,dict(parent=n,added=len(u),touched=v,inserted=support.bit_count() if support is not None else None,
                     outside=out,parent_active=count,block=fam,location=level,config=rep)
def makecases():
    label='protecthold';a=[]
    for f,fam in enumerate(types):
        for g,level in enumerate(locations):
            for rep in range(9):
                seed=524348791+f*100000+g*1000+rep
                data,z=case(fam,level,rep,seed);n,r,t=canonical(data)
                name=f'protecthold{f}{g}{rep}'
                assert n<=1024 and r<=512 and r>=80 and n-r<=512
                path=Path('inputs',name+'.txt')
                if path.exists():assert path.read_bytes()==data
                else:path.write_bytes(data)
                a.append(dict(id=name,stage=label,family=fam+'-'+str(level),n=n,k=n-r,r=r,w=-1,params=z,seed=seed,
                   rref_sha256=t,rref=t,sha256=digest(data),target=None,target_kind='unlabeled'))
    fresh(label,a);Path(label+'.json').write_text(json.dumps(a,indent=2)+'\n')
    print(len(a),[(k,min(x[k] for x in a),max(x[k]for x in a))for k in('n','k','r')])
def policy(view=1,mode=3,r=64,b=4,t=256,u=16,base=None):
    if base is None:base=previous()['partial']
    return '-'.join(map(str,('e',view,mode,r,b,t,u,base)))
def arms():
    p0=previous()
    a={'joint':policy(),'main':p0['partial'],'plain':p0['vanilla'],'short':p0['short-best'],'full':p0['full-best'],
       'exact':policy(0,2),'inner':policy(0,3),'independent':policy(1,0),'random':policy(2,3),'unrestricted':policy(4,3),
       'raw':policy(3,3),'small':policy(r=40),'large':policy(r=104),
       'no-cut':policy(b=4,t=128,u=66),'random-no-cut':policy(2,3,b=4,t=128,u=66),'unrestricted-no-cut':policy(4,3,b=4,t=128,u=66),
       'single':policy(b=1,t=1024),'long':policy(t=1024),'unlock':policy(base=p0['full-best'])}
    for key in ('joint','random','main'):a['scalar-'+key]='z-'+a[key]
    return a
def plan():
    label='protecthold'
    if not Path(label+'.json').exists():makecases()
    a=json.load(open(label+'.json'));A=arms()
    assert len(set(A.values()))==len(A)
    make(label,[v['id']for v in a],[62072301,62072302,62072303],list(A.values()),1.75,552306410)
if __name__=="__main__":plan()
