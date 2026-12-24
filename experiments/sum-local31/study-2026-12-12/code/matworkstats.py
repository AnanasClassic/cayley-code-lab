"""Fixed-work audit. Only methods using precisely the same trial budget enter."""
from collections import Counter,defaultdict
from pathlib import Path
from statistics import mean
import json,gzip,math
import numpy as np
from matworkplan import SEEDS,STEPS,plan
from matworkrun import validate
from divstats import ci,sign,write,verify,META,canonical,digest
COMPARE=[('support',v)for v in ('physical','whole','thermal')]+[('local',v)for v in ('physical','support','independent','arbitrary')]
def load():
    H,P=plan();dest=Path('results/matwork');A={v['id']:v for v in H};META.update(A)
    assert H==json.load(open('matwork.json')) and P==json.load(open(dest/'plan.json'))
    assert len(set(v['rref_sha256']for v in H))==len(A)==96
    for name,h in A.items():
        raw=Path('inputs',name+'.txt').read_bytes()
        assert digest(raw)==h['sha256'] and canonical(raw)==(h['n'],h['r'],h['rref_sha256'])
    names={m:k for k,m in P['methods'].items()}
    assert len(list(dest.glob('*.json.gz')))==len(P['groups'])==288
    waves=defaultdict(dict);binaries=set();seen=set();rows=[];num=0
    for j,(name,seed,order) in enumerate(P['groups']):
        assert (name,seed)not in seen and seed in SEEDS;seen.add((name,seed))
        z=json.loads(gzip.decompress((dest/f'{j:05}.json.gz').read_bytes()))
        assert (z['name'],z['seed'],[v['method']for v in z['rows']])==(name,seed,order)
        assert len(z['cpu'])==1 and isinstance(z['cpu'][0],int)
        host=z['host'],z['cpu'][0]
        assert waves[z['wave']].setdefault(z['rank'],host)==host
        binaries.add(z['binaries']['geosearch'])
        validate(z['rows'],names,STEPS)
        h=A[name];k=h['k']
        limit=min(r['counts']['checks']for r in z['rows'])
        for r in z['rows']:
            m=names[r['method']];L=r['counts'];events=r['events'];info=L['record']
            assert L['bases']==STEPS
            verify(name,events);num+=len(events)
            assert all(t<=P['seconds']for t,w,s in events)
            accepted=[(int(u[4]),int(u[5]),int(u[2]))for u in info if u[0]=='U']
            assert 0<accepted[0][1]<=limit
            best=min(w for b,c,w in accepted if c<=limit)
            heads=[u for u in info if u[0]=='F']
            def tag(key):return next(v[2:]for v in heads if v[1]==key)
            grades=list(map(int,tag('grade')))
            assert int(tag('laws')[6])==4*k
            assert L['checks']==4*k+k*(k+1)//2+sum(grades[1:])
            assert int(tag('dirs')[2])==0
            assert L['quick']==L['queries']*32
            assert L['inserts']==STEPS*math.comb(k//2,2)
            assert L['queries']==STEPS*math.comb(k-k//2,2)
            geo=tag('geo')
            rows.append(dict(name=name,family=h['family'],seed=seed,tag=m,n=h['n'],k=k,bases=L['bases'],
                    quick=L['quick'],inserts=L['inserts'],queries=L['queries'],swaps=L['swaps'],checks=L['checks'],
                    limit=limit,w=events[-1][1],matched=best,words=len(events),basis=tag('m')[0],active=geo[1],
                    steps=accepted[-1][0],dim=int(geo[0]),planted=h['params']['M'],records=int(tag('dirs')[4]),
                    cost=int(tag('dirs')[6]),discard=int(tag('dirs')[3]),cpu=host[1]))
    for w,t in waves.items():
        assert len(t)==len(set(t.values()))
        print('unique',w,len(t),set(x[0]for x in t.values()))
    assert len(rows)==len(H)*len(SEEDS)*8 and len(binaries)==1
    print('verified',len(H),len(rows),num,'improvements',next(iter(binaries)))
    print('matrix/start pairs with exact planted dimension in physical',
          sum(v['tag']=='physical'and v['dim']==v['planted']for v in rows))
    return H,rows
def analyze():
    H,rows=load()
    write('matwork-runs',rows)
    summary=[];by=[]
    A={x['id']:x for x in H};keys=sorted(A)
    I={(x['name'],x['seed'],x['tag']):x for x in rows}
    assert len(I)==len(rows)
    g=[A[h]['family']for h in keys];n=np.array([A[h]['n']for h in keys])
    for key in ('w','matched'):
        X={t:np.array([sum(I[h,s,t][key]for s in SEEDS)for h in keys])/len(SEEDS)for t in {z['tag']for z in rows}}
        for a,b in COMPARE:
            raw=X[a]-X[b];D=100*raw/n
            lo,hi=ci(np.stack([raw,D],axis=1),g,20000)
            summary.append(dict(metric=key,first=a,other=b,H=len(D),a=X[a].mean(),b=X[b].mean(),raw=raw.mean(),
                raw_low=lo[0],raw_high=hi[0],delta_pp=D.mean(),lo=lo[1],hi=hi[1],wins=(D<0).sum(),ties=(D==0).sum(),
                losses=(D>0).sum(),p_sign=sign(D)))
            for f in sorted(set(g)):
                mask=np.array([u==f for u in g])
                by.append(dict(metric=key,first=a,other=b,family=f,H=mask.sum(),delta_pp=D[mask].mean(),
                           wins=(D[mask]<0).sum(),ties=(D[mask]==0).sum(),losses=(D[mask]>0).sum()))
    assert len(summary)==14
    m=0.
    for i,r in enumerate(sorted(summary,key=lambda x:x['p_sign'])):
        m=max(m,min(1.,(len(summary)-i)*r['p_sign']));r['p_holm']=m
    write('matwork-family',by);write('matwork-primary',summary)
    for r in summary:
        print(r['metric'],r['first'],r['other'],*[f'{r[x]:.6g}'for x in ('a','b','delta_pp','lo','hi','wins','ties','losses','p_holm')])
if __name__=='__main__':analyze()
