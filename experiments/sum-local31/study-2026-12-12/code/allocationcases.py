"""Blind synthetic panel with repeated columns and a random binary parent.
Rebuilds from integer seeds. Only H is passed to the timed code.
"""
from pathlib import Path
import random,json,collections,sys
from panels import rawtext,scramble,random_rows
from prepare import canonical,digest
GROUPS=[
 ("thin",[(2,1,8)]),("pairs",[(2,1,2)]),("crowded",[(2,3,4)]),
 ("third",[(3,1,5)]),("triple",[(3,1,3)]),("balance",[(3,1,2)]),
 ("quad",[(4,1,4)]),("five",[(5,1,8)]),("six",[(6,1,6)]),
 ("mixA",[(2,1,4),(4,1,5)]),("mixB",[(2,3,10),(3,3,10)]),
 ("mixC",[(2,1,4),(3,3,20),(5,1,10)])]
def instance(law,N,k,seed):
    rng=random.Random(seed)
    h=random_rows(N,k,rng)
    positions=list(range(N));rng.shuffle(positions)
    repeats=[1]*N
    for c,a,b in law:
        for _ in range(round(N*a/b)):repeats[positions.pop()]=c
    n=N
    for i,c in enumerate(repeats):
        for _ in range(c-1):
            h.append((1<<i)|(1<<n));n+=1
    assert n==sum(repeats)
    return rawtext(n,scramble(n,h,rng,True)),dict(sorted(collections.Counter(repeats).items()))
def generate(label):
    import mergepanel
    base,rangeN,copies={'allocdev':(394155068,[252,330,408],1),'allochold':(96385742,[240,300,360,420],3)}[label]
    arr=[]
    for j,(g,law) in enumerate(GROUPS):
        for l,N in enumerate(rangeN):
            for d,rate in enumerate((35,50,65)):
                for rep in range(copies):
                    z=l*100+d*10+rep
                    s=base+j*1000+z;k=round(N*rate/100)
                    raw,hist=instance(law,N,k,s);n,r,t=canonical(raw)
                    assert k==n-r and k<=512 and N-k>=80 and n<=1024
                    h=f'{label}{j:02d}{z:03d}';path=Path('inputs',h+'.txt')
                    if path.exists():assert path.read_bytes()==raw
                    else:path.write_bytes(raw)
                    arr.append(dict(id=h,stage=label,family=g,source=s,n=n,k=k,r=r,J=0,L=0,z=0,
                      params=dict(size=N,rate=rate,repeat=rep,hist=hist,mults=law),sha256=digest(raw),
                      rref_sha256=t,rref=t,target=None,target_kind='unlabeled'))
    mergepanel.fresh(label,arr)
    out=Path(label+'.json');body=json.dumps(arr,indent=2)+'\n'
    if out.exists():assert out.read_text()==body
    else:out.write_text(body)
    print(label,len(arr),[(s,min(u[s]for u in arr),max(u[s]for u in arr))for s in ('n','k','r')])
def make(label):
    for r in json.load(open(label+'.json')):
        p=r['params'];f=Path("inputs",r['id']+".txt")
        if f.exists():raw=f.read_bytes()
        else:
            raw,hist=instance(p['mults'],p['size'],r['k'],r['source'])
            assert {str(k):v for k,v in hist.items()}==p['hist']
        assert digest(raw)==r['sha256']
        if not f.exists():f.write_bytes(raw)
    print('H hashes verified',label)
if __name__=="__main__":
    if len(sys.argv)>2:make(sys.argv[1])
    else:generate(sys.argv[1])
