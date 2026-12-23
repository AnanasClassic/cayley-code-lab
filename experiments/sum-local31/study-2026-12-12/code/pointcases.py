"""Binary subcodes of complete projective blocks.
Profile weights specify approximate fractions of the parent dimension.
"""
from pathlib import Path
import random,json
from panels import rawtext,scramble,random_rows
from prepare import canonical,digest
MODELS={
 'S2':[(2,1,1.)],
 'S3':[(3,1,1.)],
 'S4':[(4,1,1.)],
 'bit-S2':[(1,1,.65),(2,1,.35)],
 'S2-bit':[(1,1,.24),(2,1,.76)],
 'bit-S3':[(1,1,.5),(3,1,.5)],
 'S2-S3':[(2,1,.5),(3,1,.5)],
 'S2-S4':[(2,1,.75),(4,1,.25)],
 'bits-S2-S3':[(1,1,.4),(2,1,.38),(3,1,.22)],
 'S2-doubled':[(2,2,1.)],
 'S2-and-doubled':[(2,1,.7),(2,2,.3)],
 'doubles-S2':[(1,2,.5),(2,1,.5)],
 'tripled-S3':[(1,3,.32),(3,1,.68)],
 'combined':[(1,1,.25),(1,3,.18),(2,1,.27),(3,1,.3)],
 'twice-and-once':[(1,1,.5),(1,2,.5)],
 'bit-costs':[(1,1,.50),(1,2,.27),(1,4,.23)]}
def profile(g,length):
    kinds=MODELS[g];ratio=sum(c*(2**p-1)*f/p for p,c,f in kinds)
    M=min(length,int(995/ratio))
    # Keep several lengths even for p=4 where physical expansion limits M.
    if M<length:M=236+round((min(length,428)-230)/198*(M-236))
    return [(p,c,round(M*f/p))for p,c,f in kinds]
def instance(classes,k,seed):
    rng=random.Random(seed)
    m=sum(p*a for p,c,a in classes)
    h=random_rows(m,k,rng)
    start=0;n=m
    for p,c,a in classes:
        for i in range(a):
            for mask in range(1,1<<p):
                for _ in range(c-int(mask.bit_count()==1)):
                    h.append((mask<<start)|(1<<n));n+=1
            start+=p
    assert start==m and n==sum(c*((1<<p)-1)*a for p,c,a in classes)
    return rawtext(n,scramble(n,h,rng,True))
def generate(label):
    import mergepanel
    base,sizes,reps={'pointdev':(261590341,[252,345,407],1),
                     'pointhold':(535891721,[240,300,360,420],2)}[label]
    obj=[]
    for j,g in enumerate(MODELS):
        for l,size in enumerate(sizes):
            cls=profile(g,size);m=sum(p*a for p,c,a in cls)
            for d,rate in enumerate([35,50,65]):
                k=round(m*rate/100)
                for rep in range(reps):
                    z=100*l+10*d+rep;seed=base+1000*j+z
                    raw=instance(cls,k,seed);n,r,t=canonical(raw)
                    assert k==n-r and k<350 and m-k>=80 and n<=1024,(g,cls,n,m,k)
                    h=f'{label}{j:02d}{z:03d}';path=Path('inputs',h+'.txt')
                    if path.exists():assert path.read_bytes()==raw
                    else:path.write_bytes(raw)
                    obj.append(dict(id=h,stage=label,family=g,source=seed,n=n,k=k,r=r,J=0,L=0,z=0,
                      params=dict(size=m,range=size,rate=rate,repeat=rep,kinds=cls),
                      sha256=digest(raw),rref_sha256=t,rref=t,target=None,target_kind='unlabeled'))
    mergepanel.fresh(label,obj)
    out=Path(label+'.json');body=json.dumps(obj,indent=2)+'\n'
    if out.exists():assert out.read_text()==body
    else:out.write_text(body)
    print(label,len(obj),[(s,min(u[s]for u in obj),max(u[s]for u in obj))for s in ('n','k','r')])
def make(label):
    for r in json.load(open(label+'.json')):
        p=r['params'];f=Path("inputs",r['id']+".txt")
        if f.exists():raw=f.read_bytes()
        else:raw=instance(p['kinds'],r['k'],r['source'])
        assert digest(raw)==r['sha256']
        if not f.exists():f.write_bytes(raw)
    print("verified all H hashes",label)
if __name__=="__main__":
    import sys
    if len(sys.argv)>2:make(sys.argv[1])
    else:generate(sys.argv[1])
