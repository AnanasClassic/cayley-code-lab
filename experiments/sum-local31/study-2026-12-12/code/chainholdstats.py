"""Verify the frozen CHAINHOLD panel and compute the 32 prespecified contrasts."""
from pathlib import Path
import math,csv,gzip,json,sys,hashlib,collections
import numpy as np
from chainholdplan import ARMS,SECONDS,MAXIMUM,POWERS,RUNS,FAMILIES,make,presentation,plan
from divstats import ci,sign
from flatdistance import generator,total_xor
import manypass
BUDGET=10**9
PAIRS=[('peel',s)for s in ('mix','sorted','pairs','fine','priced','radius')]+[('early','peel'),('paired','pairs')]

def layers(v,even,initial,power):
    PEAK=(1<<power)*7//10-1
    target=initial
    Q=N=T=0;last=0;stop=False
    for e in v['stages']:
        assert not stop and e['D']==target and target<=MAXIMUM
        label=e['result']
        assert label in ('parity','excluded','time','hit')
        if label=='parity':
            assert even and target%2;target+=1;continue
        assert not(even and target%2)
        obs=e.get('batches',[e])
        for j,c in enumerate(obs):
            assert c['result']in ('hit','excluded','time')and (j==len(obs)-1 or c['result']=='excluded')
            assert 0<=c['queries']<=c['planned'] and c['peak']<=PEAK
            assert c['result']!='excluded'or c['queries']==c['planned']
            Q+=c['queries'];N+=c['passes'];T=max(T,c['peak'])
        if label=='excluded':
            assert sum(x['queries']for x in obs)==e['planned']
            target+=1
        else:
            assert label!='hit'or(obs and obs[-1]['result']=='hit' and v['weight']==target)
            stop=True
        last=e['planned']
    assert v['lower']==target and v['queries']==Q and v['peak']==T and v['passes']==N
    assert v['stop']!='layer'or target==MAXIMUM+1
    return last

def audit(interim=False):
    H,pl=plan();dest=Path('results/chainhold')
    assert H==json.load(open('chainhold.json'))and pl==json.load(open(dest/'plan.json'))
    assert len(set(z['rref_sha256']for z in H))==len(H)==216 and len(pl['groups'])==864
    A={z['id']:z for z in H}
    assert interim or len(list(dest.glob('*.json.gz')))==864
    waves=collections.defaultdict(dict);binaries=set();seen=set();rows=[];agreed=set()
    for i,(name,key,power,order) in enumerate(pl['groups']):
        file=dest/f'{i:05d}.json.gz'
        if interim and not file.exists():continue
        assert (name,key,power)not in seen and key in RUNS;assert power in POWERS;seen.add((name,key,power))
        y=json.loads(gzip.decompress(file.read_bytes()))
        assert (y['name'],y['seed'],y['power'],[v['method']for v in y['rows']])==(name,key,power,order)
        assert set(order)==set(ARMS)and len(order)==len(ARMS)
        assert len(y['cpu'])==1 and isinstance(y['cpu'][0],int)
        slot=y['host'],y['cpu'][0];wave=y['wave']
        assert y['rank']==i%24 and waves[wave].setdefault(y['rank'],slot)==slot
        binaries.add(tuple(sorted(y['binaries'].items())))
        m=A[name];n,h,blocks=make(m)
        u,R,pi=presentation(m,key)
        assert u==n and sorted(pi)==list(range(n))
        inv=[0]*n
        for j,c in enumerate(pi):inv[c]=j
        G,k,_=generator(n,R)
        groups,progress=manypass.discover(G,P=8,rounds=8,seed=key)
        gh=hashlib.sha256(json.dumps(groups).encode()).hexdigest()
        assert k==m['k'] and len({j for b in groups for j in b})==sum(map(len,groups))
        assert all(total_xor([G[i]for i in b])==0 for b in groups)
        C=[sum((x>>i&1)<<j for j,x in enumerate(h))for i in range(n)]
        first=1 if 0 in C else 2 if len(set(C))<n else 3
        even=total_xor(G)==0
        assert len({(v['row_bound'],v['hashgroups'],v['groups'],v['residual'])for v in y['rows']})==1
        for v in y['rows']:
            method=v['method'];e=v['exact'];t=v['total'];q=v['queries']
            assert v['n']==n and v['k']==k and v['residual']==m['r']-v['groups']
            assert v['hashgroups']==gh and v['progress']==progress and len(groups)==v['groups'] and v['additional']==n-sum(map(len,groups))
            assert e==(v['weight']==v['lower'])==(v['stop']=='exact')
            assert 0<v['lower']<=v['weight']<=v['row_bound']<=n
            assert t>0 and t+.00001>=v['seconds']+v['pre'] and v['seconds']+.003>=v['setup']+v['kernel_time']+v['plan_time']
            assert v['stop']in('layer','time','exact')
            assert v['stop']!='time'or t>=SECONDS-.01
            assert 1<=min(v['support'])and max(v['support'])<=n
            I=sorted(inv[a-1]for a in v['support']);Z=sum(1<<j for j in I)
            assert len(I)==len(set(I))==v['weight'] and all((z&Z).bit_count()%2==0 for z in h)
            S=' '.join(str(j+1)for j in I)
            last=layers(v,even,first,power)
            ok=e and t<=SECONDS
            rows.append(dict(name=name,family=m['family'],n=n,k=v['k'],B=m['B'],c=m['c'],setting=m['setting'],seed=key,power=power,method=method,
                             host=slot[0],cpu=slot[1],job=y['slurm'],wave=wave,groups=v['groups'],additional=v['additional'],residual=v['residual'],
                             planted=len(blocks),weight=v['weight'],row_bound=v['row_bound'],lower=v['lower'],queries=q,
                             peak=v['peak'],passes=v['passes'],setup=v['setup']+v['pre'],kernel=v['kernel_time'],plan_time=v['plan_time'],
                             wall=t,stop=v['stop'],exact=int(e),byclock=int(ok),time=t if ok else SECONDS,
                             work=min(q,BUDGET) if ok else BUDGET,censored=int(not ok and q<BUDGET),over=int(q>=BUDGET),
                             before=int(q<BUDGET and ok),last_plan=last,support=S))
    assert len(rows)==len(seen)*len(ARMS) and len(binaries)==1
    print(len(seen),'groups',len(rows),'verified words',next(iter(binaries)))
    for k,g in waves.items():
        assert len(set(g.values()))==len(g)
        print(k,len(g),'distinct slots',set(a[0]for a in g.values()))
    by=collections.defaultdict(list)
    for r in rows:by[r['name']].append(r)
    bounds=[]
    for name,q in sorted(by.items()):
        assert interim or len(q)==len(RUNS)*len(POWERS)*len(ARMS)
        lo=max(x['lower']for x in q);hi=min(x['weight']for x in q)
        assert lo<=hi
        for x in q:
            x['agreed']=int(hi==lo);x['hit']=int(x['weight']==hi)if hi==lo else None
        bounds.append(dict(name=name,family=A[name]['family'],lower=lo,upper=hi,exact=int(lo==hi),groups=len(make(A[name])[2]),
            support=min(r['support']for r in q if r['weight']==hi),ontime=int(any(v['byclock']for v in q))))
    print('union certificates including overrun',sum(r['exact']for r in bounds),'of',len(bounds))
    return H,rows,bounds

def groups(H,rows):
    ids=sorted((x['id'],x['family'])for x in H);g=[v for _,v in ids]
    y={(r['name'],r['seed'],r['method']):r for r in rows}
    keys='time work exact byclock weight lower queries peak wall setup plan_time kernel censored over before'.split()
    stat={};overall=[];grouped=[];curves=[]
    for m in ARMS:
        V=np.array([[[y[a,k,m][f]for f in keys]for k in RUNS]for a,_ in ids],float)
        stat[m]=V.mean(1)
        for group in ('all',*FAMILIES):
            I=np.array([group=='all' or group==w for w in g])
            X=V[I];q=X.mean((0,1))
            (overall if group=='all'else grouped).append(dict(family=group,method=m,H=len(X),**dict(zip(keys,q)),
                proofs=int(X[:,:,3].sum()),all2=int((X[:,:,3].sum(1)==2).sum()),any2=int((X[:,:,3].sum(1)>0).sum()),
                max_peak=int(X[:,:,7].max()),median_ms=float(np.median(X[:,:,8])*1000),
                incomplete_under_cap=int(X[:,:,12].sum()),work_under_cap=int(X[:,:,14].sum())))
        vis=[z for z in rows if z['method']==m]
        for b in (100000,1000000,5000000,10000000,25000000,50000000,100000000,250000000,500000000,BUDGET):
            curves.append(dict(method=m,measure='queries',cap=b,solved=sum(int(x['byclock']and x['queries']<=b)for x in vis),trials=len(vis)))
        for b in (.1,.25,.5,1,2,5,10,15,20,30,45,60,90,SECONDS):
            curves.append(dict(method=m,measure='seconds',cap=b,solved=sum(int(x['byclock']and x['wall']<=b)for x in vis),trials=len(vis)))
    contrasts=[]
    for m,b0 in PAIRS:
        X=stat[m];Y=stat[b0];Z=X-Y
        a,b=ci(Z[:,:2],g,20000)
        for j in (0,1):
            d=Z[:,j];w=int((d<0).sum());l=int((d>0).sum())
            contrasts.append(dict(first=m,second=b0,metric=keys[j],H=len(d),value=X[:,j].mean(),other=Y[:,j].mean(),delta=d.mean(),
                lo=a[j],hi=b[j],wins=w,losses=l,ties=len(d)-w-l,p=sign(d)))
    return overall,grouped,contrasts,curves

def combined(H,rows):
    z=[[],[],[],[]]
    for power in POWERS:
        for t,A in zip(z,groups(H,[v for v in rows if v['power']==power])):
            t.extend(dict(power=power,**r)for r in A)
    overall,grouped,contrasts,curves=z
    assert len(contrasts)==32
    mx=0
    for j,d in enumerate(sorted(contrasts,key=lambda t:t['p'])):
        mx=max(mx,min(1.,d['p']*(len(contrasts)-j)));d['adjusted']=mx
    for d in overall:
        print(d['power'],d['method'],*[round(d[z],5)for z in ('proofs','all2','any2','work','time','incomplete_under_cap','peak','wall','setup','plan_time')])
    for d in contrasts:
        print(d['power'],d['first'],d['second'],d['metric'],*[format(d[z],'.6g')for z in ('delta','lo','hi','adjusted')])
    return overall,grouped,contrasts,curves

def save(path,data):
    with open(path,'w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
def report(dest='tables'):
    H,rows,bounds=audit()
    Z=combined(H,rows)
    for k,t in zip(('runs','bounds','summary','groups','tests','curves'),[rows,bounds,*Z]):
        save(Path(dest)/('chainhold-'+k+'.csv'),t)
if __name__=='__main__':report(*sys.argv[1:])
