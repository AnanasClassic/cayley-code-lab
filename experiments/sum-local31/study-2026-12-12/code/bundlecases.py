"""Synthetic multiplicity panel. Families differ both before and after repetition."""
import panels as p
from prepare import canonical,digest
from mergepanel import fresh
import random,json,collections
from pathlib import Path
from numstudy import d0
def inserted(n,k,t,rng):
    # Force the first t coordinates to be the support of a codeword.
    x=(1<<t)-1
    while True:
        h=[rng.getrandbits(n)for _ in range(n-k)]
        h=[a^((a&x).bit_count()%2)for a in h]
        if p.rank(h)==n-k:return h
families=('few','pairs','triples','random','long','even','qc','selforth','shortened','pinned','zeros','distinct')
def case(fam,i,seed):
    rng=random.Random(seed)
    n=300+6*i;k=round(n*[.36,.42,.49,.56,.63][(i+2*(i//5))%5]);t=0
    if fam=='even':h=p.random_even(n,k,rng)
    elif fam=='qc':
        j,l=[(2,5),(3,5),(2,6),(3,7),(4,7),(3,6)][i%6]
        z=round(n/l);n=l*z;h=p.circulant(rng,j,l,z)
    elif fam=='selforth':
        k=n//2;h=p.orthogonal(rng,k)
    elif fam=='shortened':h=p.bch(n,round((n-k)/9),9,rng)
    elif fam=='pinned':
        t=max(5,(d0(n,k)-2)//2);h=inserted(n,k,t,rng)
    else:h=p.random_rows(n,k,rng)
    reps=n//5
    if fam=='few':copies=rng.sample(range(n),n//18)
    elif fam=='triples':copies=rng.sample(range(n),reps//2)*2
    elif fam=='long':copies=rng.sample(range(n),n//24)*5
    elif fam=='random':copies=rng.choices(range(n),k=n//4)
    elif fam=='distinct':copies=[]
    elif fam=='zeros':copies=rng.sample(range(n),n//12)+[None]*(n//10)
    elif fam=='pinned':copies=list(range(t))+rng.sample(range(t,n),reps-t)
    elif fam=='qc':copies=list(range(n//l))
    else:copies=rng.sample(range(n),reps)
    for j,c in enumerate(copies):h.append((0 if c is None else 1<<c)|(1<<(n+j)))
    # Randomly change the basis of checks, then shuffle the coordinates.
    N=n+len(copies)
    raw=p.rawtext(N,p.scramble(N,h,rng,True))
    return raw,dict(original=n,added=len(copies),inserted=2*t or None)
def generate(label='bundlehold',per=16,base=583191321):
    arr=[]
    for j,fam in enumerate(families):
        for i in range(per):
            seed=base+j*1000+i
            raw,z=case(fam,i,seed)
            n,r,t=canonical(raw);k=n-r
            assert k>=60 and k<=512 and r<=512 and z['original']-k>=80,(fam,i,n,k,r,z)
            name=f'{label}{j:02d}{i:03d}'
            path=Path('inputs',name+'.txt')
            if path.exists():assert path.read_bytes()==raw
            else:path.write_bytes(raw)
            arr.append(dict(id=name,n=n,k=k,r=r,w=-1,family=fam,seed=seed,params=z,sha=digest(raw),rref=t,
                            sha256=digest(raw),rref_sha256=t,target=None,target_kind='unlabeled',J=0,L=0,z=0,stage=label))
    fresh(label,arr)
    Path(label+'.json').write_text(json.dumps(arr,indent=2)+'\n')
    print(label,len(arr),[(s,min(u[s]for u in arr),max(u[s]for u in arr))for s in ('n','k','r')])
if __name__=='__main__':generate()
