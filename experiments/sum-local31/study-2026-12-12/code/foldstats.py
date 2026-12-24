from foldplan import design,name
from pathlib import Path
from panostats import load,ci,write,sign,weight
from statistics import mean
import numpy as np,json
from math import comb
IMP='i-4-10-0-0'
def traits(m):
    p=m.split('-')
    if p[0]=='z':p=p[1:]
    kind,e=p[:2]
    if len(p)==2:return (kind,e,0,0,0,12,100,48,128,2048,100)
    return (kind,e,*map(int,p[2:]))
def extract(p,H,v):
    h,s,m=v['name'],v['seed'],v['method']
    n,k,r=H[h]['n'],H[h]['k'],H[h]['r'];a=v['counts'];T=a['record'];steps=p['rounds']
    q=dict(name=h,family=H[h]['family'],n=n,k=k,r=r,J=H[h]['J'],L=H[h]['L'],seed=s,method=m,job=v['job'],cpu=v['cpu'],
       wall=weight(v,p['seconds']),early=weight(v,p['seconds']/4),elapsed=v['wall'],bases=a["bases"],checks=a["checks"])
    if m==IMP:return q,None
    mode,g,G,o,pad,tau,u,b,count,cycle,scale=traits(m)
    zz=next(z for z in T if z[:2]==['F','mask'])
    gs,ob,pa,sig,threshold,wid,ab,rs,vscale,b2,b3,b4,active,thin,fills=map(int,zz[2:])
    if len(m.split('-'))>2:assert (gs,ob,pa,sig,threshold,ab,rs,vscale)==(G,o,pad,b,tau,count,cycle,scale)
    else:assert gs==ob==pa==0 and sig==64 and threshold==12 and ab==128 and rs==2048 and vscale==100
    L=min(k//2,256);Q=comb(k-L,2);base=a['bases'];A=comb(k+1,2)
    assert a['inserts']==base*comb(L,2) and a['queries']==base*Q and a['quick']==base*Q*(max(1,G)if mode in ('hit','top')else 1)
    assert a['moves'][0]==(base-(base-1)//cycle)*count
    assert a['moves'][0]>=a['moves'][1]>=a['moves'][2]==a['swaps']
    if G and mode in ('hit','top'):
        assert 0<=(b2+b3+b4)==a['checks']-A and 0<=thin<=base and 0<=active<=r*base
        assert pad or not b3+b2
    else:assert b2==b3==b4==active==thin==fills==0
    q.update(policy=g,nprobe=G,observe=o,pad=pad,attempts=count,temperature=scale,rr=cycle,tau=tau,width=wid,active=active/base/r,
         thin=thin/base,bases_s=base/v['wall'],checks_s=a['checks']/v['wall'],hits=(a['checks']-A)/a['quick'],
         accepted=a['swaps']/base,legality=a['moves'][1]/a['moves'][0])
    events=[z for z in T if z[0]=='U'];assert len(events)==len(v['events'])
    trace=[]
    for z,(u,y,ids)in zip(events,v['events']):
        _,time,wt,d,bs,cc,*_=z;bb=int(bs);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=a['checks'] and bb<=a['bases']
        if bb:assert int(d)in (2,3,4) and cc>A
        else:assert cc<=A
        assert not trace or trace[-1][1]<cc
        trace.append((bb,cc,y,ids))
    if steps:
        x=next(z for z in T if z[:2]==['F','fixed'])
        _,_,bs,prop,leg,ok,adds,queries,quick,test,wt,t=x
        assert int(bs)==steps and int(prop)==(steps-(steps-1)//cycle)*count
        assert int(quick)==steps*Q*(max(1,G)if mode in ('hit','top')else 1)
        assert int(wt)==min(w for b,c,w,d in trace if b<=steps) and int(test)<=a['checks']
        assert all((b<=steps)==(c<=int(test))for b,c,*_ in trace)
        q.update(fixed=int(wt),compare=int(quick),full=int(test),proposals=int(prop),legal=int(leg),passed=int(ok),fixed_time=float(t))
        if mode!='hit':assert int(test)==A+steps*Q
    return q,(base,trace)
def dev():
    l='folddev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==21000
    rec=[extract(p,H,x)[0]for x in rows];write(l+'-runs',rec)
    out=[];winners={}
    names=sorted(H);seeds=S
    by={(v['name'],v['seed'],v['method']):v for v in rec}
    for group in ('all','J3','J4','J5','J67','J45','J47'):
        hs=[h for h in names if group=='all'or(group=='J47'and H[h]['J']>3)or str(H[h]['J'])in group[1:]]
        batch=[]
        for tag,m in D.items():
            r=[by[x,s,m]for x in hs for s in seeds]
            z=dict(group=group,H=len(hs),tag=tag,method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
            if m!=IMP:z.update({k:mean(x[k]for x in r)for k in ('bases_s','accepted','active','legality','checks_s','hits','thin')})
            batch.append(z)
        batch.sort(key=lambda x:(x['primary'],x['early'],x['method']))
        out.extend(batch)
        print(group,[(x['tag'],round(x['wt'],3),round(x['primary'],4))for x in batch[:5]])
        print('controls',[(x['tag'],round(x['wt'],3),round(x['primary'],4))for x in batch if x['tag']in('log','corr','rich','impulse')])
        winners[group]=dict(best=batch[0]['method'])
        for key,sel in (('direct',lambda v:v['method']!=IMP and traits(v['method'])[2]==0),
                        ('group',lambda v:v['method']!=IMP and traits(v['method'])[2]>0 and traits(v['method'])[3]!=5),
                        ('fixed',lambda v:v['method']!=IMP and traits(v['method'])[2]>0 and traits(v['method'])[3]==0)):
            winners[group][key]=next(q for q in batch if sel(q))['method']
    write(l+'-rank',out);Path('tables/folddev-winners.json').write_text(json.dumps(winners,indent=2)+'\n')
if __name__=='__main__':dev()
