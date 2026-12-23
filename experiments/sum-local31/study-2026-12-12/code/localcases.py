"""Local parity constraints in globally coupled random codes. Inputs are H only."""
from pathlib import Path
import random,json
from mergepanel import fresh
import panels as p
from prepare import canonical,digest
from bundlecases import inserted
from numstudy import d0
groups=['pairs','triples','quad','six','eight','ten','varied','fan','overlap','hamming','double','pinned','full']
def case(fam,n,k,fraction,seed):
    r=random.Random(seed)
    q=min(k-15,round(k*fraction));v=0
    if fam=='pinned':
        v=max(4,min(q//2,d0(n,k)-4));v-=v%2
        h=inserted(n,k,v,r)
    else:h=p.random_rows(n,k,r)
    a=[];c=0
    if fam=='hamming':
        for j in range(q//4):
            i=j*4
            a.extend([[i,i+1,i+3],[i,i+2,i+3],[i+1,i+2,i+3]])
    elif fam=='fan':
        for j in range(1,q,3):
            if j+2<q:a.append([0,j,j+1,j+2])
    elif fam=='overlap':
        for j in range(0,q-3,2):a.append([j,j+1,j+2,j+3])
    elif fam=='double':
        for j in range(q//5):
            i=j*5
            a.extend([[i,i+1,i+2],[i+2,i+3,i+4]])
    elif fam!='full':
        fixed={'pairs':1,'triples':2,'pinned':2,'quad':3,'six':5,'eight':7,'ten':9}.get(fam)
        while True:
            l=fixed or r.choice([1,2,2,3,4,5,7])
            if c+l>q:break
            a.append(list(range(c,c+l)))
            c+=l
    for j,u in enumerate(a):h.append((1<<(n+j))|sum(1<<i for i in u))
    if fam=='pinned':
        assert all(((1<<v)-1&x).bit_count()%2==0 for x in h)
    t=n+len(a)
    raw=p.rawtext(t,p.scramble(t,h,r,True))
    return raw,dict(parent=n,added=len(a),constraint_sizes=[len(z)+1 for z in a],fraction=fraction,
                    touched=len(set(sum(a,[]))),inserted=v or None)
def generate(label='localdev'):
    if label=='localdev':
        base=61924566;design=[(310,.46,.25),(390,.39,.45),(352,.61,.60),(398,.53,.45),(326,.35,.75),(360,.52,.7)]
    else:
        assert label=='localhold'
        base=278465322
        design=[(322+5*i,[.34,.4,.48,.54,.6,.65][(i+2*(i//6))%6],[.2,.35,.5,.65,.8,.42,.7][i%7])for i in range(18)]
    out=[]
    for j,fam in enumerate(groups):
        for i,(n,rho,f)in enumerate(design):
            k=round(n*rho);seed=base+1000*j+i;s=label+f'{j:02d}{i:03d}'
            data,params=case(fam,n,k,f,seed);N,r,t=canonical(data)
            assert k==N-r and N<=1024 and r<=512 and k<=512 and n-k>=80
            path=Path('inputs',s+'.txt')
            if path.exists():assert path.read_bytes()==data
            else:path.write_bytes(data)
            out.append(dict(id=s,stage=label,family=fam,n=N,k=k,r=r,w=-1,params=params,seed=seed,
                     rref=t,rref_sha256=t,sha256=digest(data),target=None,target_kind='unlabeled'))
    fresh(label,out);Path(label+'.json').write_text(json.dumps(out,indent=2)+'\n')
    print(label,len(out),[(s,min(x[s]for x in out),max(x[s]for x in out))for s in ('n','k','r')])
if __name__=='__main__':generate()
