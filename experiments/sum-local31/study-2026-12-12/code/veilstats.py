from veilplan import *
from panostats import load,weight,write
from statistics import mean
from collections import Counter
import csv
def unpack(p,H,r):
    h,s,m=r["name"],r["seed"],r["method"]
    meta=H[h];n,k,rank=meta['n'],meta['k'],meta['r']
    x=meta['params'];a=r['counts'];T=a['record']
    y=[q[2:]for q in T if q[:2]==['F','route']]
    q=dict(name=h,method=m,seed=s,family=meta['family'],J=x['J'],L=x['L'],n=n,k=k,r=rank,extra=x['extra'],
        wall=weight(r,p['seconds']),early=weight(r,p['seconds']/4),elapsed=r['wall'],bases=a["bases"],checks=a["checks"],
        rate=100*weight(r,p['seconds'])/n,cpu=r['cpu'],job=r['job'],parts=len(y))
    if m==U:
        assert not y
        return dict(**q,strategy="old",via=-1)
    if len(y)>1:
        assert any(z[:2]==['F','parts']for z in T)
        return dict(**q,strategy="block",via=-2)
    assert len(y)==1
    strategy,n0,k0,r0,flag,restored,recognition,passes,found,lr,covered,degree,via,prep=y[0]
    assert (int(n0),int(k0),int(r0))==(n,k,rank)
    assert int(lr)<=min(rank,int(found)) and int(covered)<=n and int(flag)==int(int(via)>0)
    if int(via)==3:assert int(lr)==rank
    if int(via)==4:assert int(lr)*100>=rank*int(m.split('/')[4])and int(covered)*100>=n*85
    q.update(strategy=strategy,via=int(via),setup=float(prep),recognized=float(recognition),passes=int(passes),found=int(found),lr=int(lr),covered=int(covered),degree=float(degree))
    return q
def dev():
    l='veildev';p,H,M,S,rows=load(l);A=design()
    assert set(A.values())==set(M)and len(rows)==len(A)*200
    rec=[unpack(p,H,x)for x in rows]
    write(l+'-runs',rec)
    out=[];winners={}
    h0={m:k for k,m in A.items()}
    for group,g in {'all':lambda x:True,'mixed':lambda x:x['extra']>0,'regular':lambda x:x['extra']==0,
                    'J3':lambda x:x['J']==3,'J45':lambda x:x['J']in (4,5),'J67':lambda x:x['J']>=6}.items():
        block=[]
        for m in M:
            v=[z for z in rec if z['method']==m and g(z)]
            z=dict(group=group,tag=h0[m],method=m,N=len(v),weight=mean(a['wall']for a in v),pp=mean(a['rate']for a in v),early=mean(100*a['early']/a['n']for a in v),
              via2=sum(a['via']==2 for a in v),via3=sum(a['via']==3 for a in v),via4=sum(a['via']==4 for a in v),
              recovered=mean(a.get('lr',0)/a['r']for a in v),cost=mean(a.get('setup',0)for a in v),active=sum(a['via']>0 for a in v))
            block.append(z)
        block.sort(key=lambda t:(t['pp'],t['early'],t['tag']))
        out.extend(block)
        winners[group]=dict(all=block[0]['tag'],grid=next(v['tag']for v in block if v['tag'].startswith('p')and v['tag'][1].isdigit()))
        print(group,[(a['tag'],round(a['pp'],4),a['active'])for a in block[:5]])
        if group=='all':
            for a in block:print(a['tag'],round(a['weight'],4),round(a['pp'],4),a['via2'],a['via3'],a['via4'],round(a['cost'],5))
    write(l+'-totals',out)
    Path('tables/veildev-winners.json').write_text(json.dumps(winners,indent=2)+'\n')
if __name__=="__main__":dev()
