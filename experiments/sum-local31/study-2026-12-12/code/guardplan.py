from bundlecases import inserted,d0,p,canonical,digest,fresh,json,Path,random
from bundleplan import methods,label,make
leaks=[0,1,2,3,4,5,6,8,10,12,16,20,'wide','away','none']
def generate():
    data=[]
    for f,u in enumerate(leaks):
        for i in range(18):
            seed=661478310+1000*f+i;r=random.Random(seed)
            n=338+5*i;k=round(n*[.36,.41,.47,.52,.57,.62][(i+2*(i//6))%6])
            w=d0(n,k)-4;count=n//5
            if u=='none':
                w=b=s=t=None;h=p.random_rows(n,k,r);copies=r.sample(range(n),count)
            else:
                s=w if u=='away'else round(w*.64)if u=='wide'else u
                w-=(w-s)%2;b=(w-s)//2;t=s+b
                assert w>=s and count>=b and t>=5
                h=inserted(n,k,t,r)
                copies=r.sample(range(t),b)+r.sample(range(t,n),count-b)
            for j,pos in enumerate(copies):h.append((1<<(n+j))|(1<<pos))
            raw=p.rawtext(n+count,p.scramble(n+count,h,r,True))
            N,m,d=canonical(raw);assert k==N-m and m<=512 and k<=512 and n-k>=80
            fam='out'+str(u)if type(u)==int else u
            name=f'guardhold{f:02d}{i:03d}'
            path=Path('inputs',name+'.txt')
            if path.exists():assert path.read_bytes()==raw
            else:path.write_bytes(raw)
            params=dict(original=n,added=count,inserted=w,projected=s,heavy=b,parent_w=t)
            data.append(dict(id=name,n=N,r=m,k=k,w=-1,family=fam,seed=seed,params=params,
                             sha256=digest(raw),rref=d,rref_sha256=d,target=None,target_kind='unlabeled',stage='guardhold'))
    fresh('guardhold',data);Path('guardhold.json').write_text(json.dumps(data,indent=2)+'\n')
    print(len(data),[(s,min(x[s]for x in data),max(x[s]for x in data))for s in ('n','k','r')])
def arms():
    v=methods()['V'];b=label(v,2,100)
    def opt(x=0,q=0,t=0,m=b,steps=12,threshold=16):
        return f'g-{x}-{q}-{t}-{steps}-{threshold}-'+m
    return {'fit':opt(),'unique':opt(m=label(v,1)),'plain':opt(m=label(methods()['B'])),
            'fixed':opt(1,0),'deterministic':opt(1,4),'walk':opt(1,4,2048),
            'random':opt(2,4,2048),'unpunctured':opt(3,4,2048),'tiny':opt(1,4,256),
            'deep':opt(1,4,8192),'switch50':opt(4,0,50),'switch200':opt(4,0,200),
            'plain-walk':opt(1,4,2048,m=label(v,1)),'direct':opt(1,4,2048,m=label(methods()['D'],2,100))}
def freeze():
    names=[v['id']for v in json.load(open('guardhold.json'))]
    m=list(arms().values());assert len(m)==len(set(m))
    make('guardhold',names,[673914381,673914382,673914383],m,1.5,18492132)
if __name__=="__main__":generate();freeze()
