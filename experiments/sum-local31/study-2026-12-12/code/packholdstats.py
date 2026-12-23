"""Verify every record of PACKHOLD and compute paired, stratified summaries."""
from pathlib import Path
import math,csv,gzip,json,sys,hashlib,collections,statistics,random
import numpy as np
from packholdplan import ARMS,CAP,D,POW,BUDGET,RUNS,FAMILIES,make,presentation,plan
from divstats import ci,sign

def load():
    H,pl=plan();dest=Path('results/packhold')
    assert H==json.load(open('packhold.json'))and pl==json.load(open(dest/'plan.json'))
    assert len(set(z['rref_sha256']for z in H))==len(H)==288 and len(pl['groups'])==864
    A={z['id']:z for z in H}
    assert len(list(dest.glob('*.json.gz')))==864
    waves=collections.defaultdict(dict);binaries=set();seen=set();W=0;rows=[]
    for i,(name,key,order) in enumerate(pl['groups']):
        assert (name,key)not in seen and key in RUNS;seen.add((name,key))
        y=json.loads(gzip.decompress((dest/f'{i:05d}.json.gz').read_bytes()))
        assert (y['name'],y['seed'],[v['method']for v in y['rows']])==(name,key,order)
        assert set(order)==set(ARMS)and len(order)==len(ARMS)
        assert len(y['cpu'])==1 and isinstance(y['cpu'][0],int)
        slot=y['host'],y['cpu'][0];wave=y['wave']
        assert waves[wave].setdefault(y['rank'],slot)==slot
        binaries.add(y['binaries']['packmeet'])
        m=A[name];n,h,blocks=make(m)
        u,R,pi=presentation(m,key)
        assert u==n and sorted(pi)==list(range(n))
        inv=[0]*n
        for j,c in enumerate(pi):inv[c]=j
        def verify(w,S):
            assert len(S)==w==len(set(S))and 1<=min(S)<=max(S)<=n
            z=sum(1<<inv[a-1]for a in S)
            assert all((r&z).bit_count()%2==0 for r in h)
            return ' '.join(map(str,sorted(inv[a-1]+1 for a in S)))
        warm=set()
        for v in y['rows']:
            method=v['method'];e=v['exact'];listed=v['listed'];t=v['total']
            assert v['n']==n and v['k']==m['k'] and v['residual']==m['r']-v['groups']
            assert v['stored']<=listed<=CAP and v['power']<=POW
            assert e==(v['weight']==v['lower'])==(v['stop']=='exact')
            assert 0<v['lower']<=v['weight']<=v['row_bound']<=n
            assert .0<t and v['total']>=v['wall']>=v['setup']>=v['plan_time']>=0.
            assert v['stop']in('record','memory','stages','exact')
            assert v['kernel_time']<=v['wall']+.002
            S=verify(v['weight'],v['support']);W+=1
            prev=v['row_bound'];j0=0;t0=0.
            for j,s,w,Y in v['events']:
                assert j0<j<=listed and t0<=s<=v['kernel_time']+.00001 and prev>w>=v['weight']
                j0,t0,prev=j,s,w;verify(w,Y);W+=1
            assert prev==v['weight']
            warm.add(v['row_bound'])
            assert listed<=CAP
            assert v['stop']!='record'or listed==CAP
            assert v['stop']!='stages'or v['lower']==D+1
            rows.append(dict(name=name,family=m['family'],n=n,k=v['k'],B=m['B'],c=m['c'],setting=m['setting'],seed=key,method=method,
                             chosen=v['chosen'],host=slot[0],cpu=slot[1],job=y['slurm'],wave=wave,
                             groups=v['groups'],additional=v['additional'],residual=v['residual'],weight=v['weight'],
                             row_bound=v['row_bound'],lower=v['lower'],listed=listed,stored=v['stored'],power=v['power'],setup=v['setup'],kernel=v['kernel_time'],
                             plan_time=v['plan_time'],wall=t,stop=v['stop'],exact=int(e),byclock=int(e and t<=BUDGET),
                             work=listed if e else CAP,time=min(t,BUDGET) if e else BUDGET,probes=v['probes'],
                             rehashes=v['rehashes'],collisions=v['collisions'],support=S))
        assert len(warm)==1
    assert len(rows)==len(H)*len(RUNS)*len(ARMS) and len(binaries)==1
    print(len(H),'matrices',len(rows),'runs',W,'witness checks',next(iter(binaries)))
    for k,g in waves.items():
        assert len(set(g.values()))==len(g)
        print(k,len(g),'distinct slots',set(a[0]for a in g.values()))
    by=collections.defaultdict(list)
    for r in rows:by[r['name']].append(r)
    bounds=[]
    for name,q in sorted(by.items()):
        assert len(q)==len(RUNS)*len(ARMS)
        lo=max(x['lower']for x in q);hi=min(x['weight']for x in q)
        assert lo<=hi
        for x in q:
            x['agreed']=int(hi==lo);x['hit']=int(x['weight']==hi)if hi==lo else None
        bounds.append(dict(name=name,family=A[name]['family'],lower=lo,upper=hi,exact=int(lo==hi),groups=len(make(A[name])[2]),
            support=min(r['support']for r in q if r['weight']==hi)))
    print('independently checked witnesses, union certificates',sum(r['exact']for r in bounds),'of',len(bounds))
    return H,rows,bounds

def estimate(H,rows):
    ids=sorted((x['id'],x['family'])for x in H);g=[v for _,v in ids]
    y={(r['name'],r['seed'],r['method']):r for r in rows}
    keys=('work','time','exact','byclock','weight','lower','listed','stored','wall','setup','plan_time','kernel')
    stat={};overall=[];grouped=[];curves=[]
    for m in ARMS:
        V=np.array([[[y[a,k,m][f]for f in keys]for k in RUNS]for a,_ in ids],float)
        stat[m]=V.mean(1)
        for group in ('all',*FAMILIES):
            I=np.array([group=='all' or group==w for w in g])
            X=V[I];q=X.mean((0,1))
            (overall if group=='all'else grouped).append(dict(family=group,method=m,H=len(X),**dict(zip(keys,q)),
                proofs=int(X[:,:,2].sum()),all3=int((X[:,:,2].sum(1)==3).sum()),any3=int((X[:,:,2].sum(1)>0).sum()),
                max_peak=int(X[:,:,7].max()),median_ms=float(np.median(X[:,:,8])*1000)))
        vis=[z for z in rows if z['method']==m]
        for b in (10000,30000,100000,300000,1000000,3000000,10000000,CAP):
            curves.append(dict(method=m,measure='records',cap=b,solved=sum(int(x['exact']and x['listed']<=b)for x in vis),trials=len(vis)))
        for b in (.01,.025,.05,.1,.25,.5,1,2,5,BUDGET):
            curves.append(dict(method=m,measure='seconds',cap=b,solved=sum(int(x['exact']and x['wall']<=b)for x in vis),trials=len(vis)))
    contrasts=[]
    for m in ARMS:
        if m=='shared':continue
        X=stat['shared'];Y=stat[m];Z=X-Y
        a,b=ci(Z[:,:4],g,20000)
        for j in (0,1):
            d=Z[:,j];w=int((d<0).sum());l=int((d>0).sum())
            contrasts.append(dict(first='shared',second=m,metric=keys[j],H=len(d),value=X[:,j].mean(),other=Y[:,j].mean(),delta=d.mean(),
                lo=a[j],hi=b[j],wins=w,losses=l,ties=len(d)-w-l,p=sign(d)))
    assert len(contrasts)==18
    mx=0
    for j,d in enumerate(sorted(contrasts,key=lambda t:t['p'])):
        mx=max(mx,min(1.,d['p']*(len(contrasts)-j)));d['adjusted']=mx
    for d in overall:
        print(d['method'],*[round(d[z],5)for z in ('proofs','all3','any3','work','time','stored','wall','setup','plan_time')])
    for d in contrasts:
        print(d['second'],d['metric'],*[format(d[z],'.6g')for z in ('delta','lo','hi','adjusted')])
    print('estimate selected',dict(collections.Counter(r['chosen']for r in rows if r['method']=='estimate')))
    return overall,grouped,contrasts,curves

def save(path,data):
    with open(path,'w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
def report(dest='tables'):
    H,rows,bounds=load()
    Z=estimate(H,rows)
    for k,t in zip(('runs','bounds','summary','groups','tests','curves'),[rows,bounds,*Z]):
        save(Path(dest)/('packhold-'+k+'.csv'),t)
if __name__=='__main__':report(*sys.argv[1:])
