"""Independent checks for the direct solver. Recompute the certificate using
only the input H, the printed coordinate sets and the completed layers."""
from pathlib import Path
import collections,json,os,random,subprocess,sys,tempfile
import layeraudit as la
from coveraudit import gen,brute,price
def parse(text):
    r=dict(events=[])
    keep=[]
    lengths=[]
    for line in text.splitlines():
        p=line.split();m=p.pop(0)
        if m=='R':
            keys='status n k lower d even stages bases checks after_probe estimate seen charged total_requested probe_time plan_time kernel_time inside visits'.split()
            assert len(keys)==len(p)
            r.update({k:(str if i==0 else float if 14<=i<18 else int)(x)for i,(k,x)in enumerate(zip(keys,p))})
        elif m=='W':r['events'].append([float(p[0]),int(p[1]),list(map(int,p[2:]))])
        elif m=='L':lengths[-1].append([*map(int,p[:-1]),float(p[-1])])
        else:
            keep.append(line)
            if m=='P':lengths.append([])
    assert 'status'in r
    p=la.parse('\n'.join(keep+['R plan 0 0 -1 0 0 0 0 0 0 0 0 0 0 0 0 0']))
    r['plans']=p['plans']
    for x,y in zip(r['plans'],lengths):x['steps']=y
    return r
def audit(info,row,method,truth=None,seconds=1e9):
    n,h,g,cols=info;k=len(g)
    assert (row['n'],row['k'])==(n,k)
    even=all(not(v.bit_count()%2)for v in g)
    assert int(even)==row['even']
    assert len(row['plans'])<=row['stages']
    r=dict(row,words=[],events=[],A=0,status='plan',cost=row['total_requested'])
    la.audit(info,r,method,None,seconds)
    d=n+1;last=0
    for t,w,s in row['events']:
        assert 0<=last<=t<=seconds+1e-8 and w<d
        assert w==len(s)==len(set(s)) and min(s)>=1 and max(s)<=n
        x=sum(1<<(j-1)for j in s)
        assert not any((x&z).bit_count()%2 for z in h)
        if truth:assert w>=truth[0]
        d=w;last=t
    assert (d if d<=n else 0)==row['d']
    lb=1+int(even)
    charged=0
    def charge(s,q):return (price(k,s,q) if method!='bz'else price(k,k,k-s+q))if q else 0
    last=0
    for p in row['plans']:
        level=[0]*len(p['sets'])
        for j,q,cost,cert,lower,t in p['steps']:
            assert 0<=j<len(level) and level[j]<q<=p['items'][j][1]
            assert last<=t<=seconds+.001;last=t
            s=p['items'][j][0]
            assert charge(s,q)-charge(s,level[j])==cost
            charged+=cost
            level[j]=q
            total=sum(x*(y+y%2*int(bool(z))) for x,y,z in zip(p['mult'],level,p['dual']))
            assert total==cert
            lim=(total+p['b']-1)//p['b']
            if any(i>item[0]for i,item in zip(level,p['items'])):lim=n+1
            if even:lim+=lim%2
            lb=max(lb,min(d,lim))
            assert lb==min(d,lower)
    assert charged==row['charged']<=row['seen']
    assert row['lower']==lb, (d,lb,row)
    if truth:assert lb<=truth[0]
    if row['status']=='exact':
        assert d==lb and row['events']
        if truth:assert d==truth[0]
    else:assert row['status']=='timeout'
    return d
def quick(ncases=260):
    exe=os.environ.get('DIRECT_EXE','build/direct')
    seed=832164518;r=random.Random(seed)
    mode='bz reduced same balanced classic hybrid optimal parity1 parity partition combined'.split()
    counter=collections.Counter();cases=runs=steps=eff=queries=0
    with tempfile.TemporaryDirectory(dir='..')as temp:
        path=Path(temp)/'H.txt'
        for i in range(ncases):
            n=r.choice(list(range(3,43)))if i%4 else r.choice([64,65,66,119,128,129,130,191,192,193,194,249,255,256])
            k=r.randint(1,min(n-1,16 if i%4 else 12));dim=n-k
            data=[]
            for j in range(dim):
                z=r.getrandbits(k)
                if i%7==1:z=1<<r.randrange(k)
                if i%7==2:z&=r.getrandbits(k)&r.getrandbits(k)
                if i%7==3:z=0
                data.append((1<<(k+j))+z)
            if i%7==4:data+=r.choices(data,k=5)+[0]
            if i%7==5:data.append((1<<n)-1)
            raw=('\n'.join(f'{x:0{n}b}'for x in data)+'\n').encode()
            info=gen(raw)
            if not info[2]:continue
            path.write_bytes(raw);cases+=1
            truth=brute(info[2])
            for m in mode:
                seed+=1
                cmd=[exe,str(path),m,str(seed),'2','0','4',str(i%2)]
                result=subprocess.run(cmd,capture_output=True,text=True)
                if result.returncode:raise ValueError((cmd,result.stderr,result.stdout[-400:],raw[:260]))
                rec=parse(result.stdout)
                audit(info,rec,m,truth,seconds=2)
                assert rec['status']=='exact',(cmd,rec)
                counter.update(p['kind']for p in rec['plans'])
                runs+=1;steps+=sum(len(p['steps']) for p in rec['plans'])
                queries+=rec['seen'];eff+=rec['charged']
    print(dict(cases=cases,runs=runs,steps=steps,charged=eff,visits=queries,plans=counter))
if __name__=='__main__':quick(int(sys.argv[1])if len(sys.argv)>1 else 260)
