from neighplan import *
from panostats import load,ci,write
from stats import weight
import numpy as np
from statistics import mean
from math import comb
from functools import lru_cache
@lru_cache(None)
def settings(m):
    return tuple(map(int,m[2:].split('-')))
@lru_cache(None)
def address(b,p,rule):
    return sorted(range(1<<b),key=int.bit_count)[:p] if rule==1 else list(range(p))
def check_counter(meta,r):
    m=r['method']
    shape=meta[r['name']]
    rule,g,klog,t,q,v,a,s,x=settings(m)
    stats=r['counts']
    rec=stats['record']
    params=next(z[2:]for z in rec if z[:2]==['F','m'])
    path,trace,valid,threshold,size,L,w=map(int,params)
    assert w==64 and L==min(256,shape['k']*s//100)and threshold==t
    b,p,*addr=map(int,next(z[2:]for z in rec if z[:2]==['F','addr']))
    assert size==(1<<(b+klog)) and p==1<<(g-klog) and address(b,p,rule)==addr
    assert stats['inserts']==stats['bases']*comb(L,2)and stats['queries']==stats['bases']*comb(shape['k']-L,2)
    assert stats['quick']==stats['queries']*(1<<g)
def analyze():
    plan,meta,ms,seeds,rows=load('neighdev')
    stats=grid3();assert set(ms)==set(sum(stats.values(),[]))
    idx={}
    for r in rows:
        check_counter(meta,r)
        idx[r['name'],r['seed'],r['method']]=r
    picks={};out=[];tab={}
    names=sorted(meta);strata=[meta[h]['family']for h in names]
    n=np.array([meta[h]['n']for h in names])
    for typ,methods in stats.items():
        rank=[]
        for m in methods:
            rule,g,l,t,q,v,a,s,x=settings(m)
            tr=[[idx[h,seed,m]for seed in seeds]for h in names]
            def values(func):return np.array([mean(func(r)for r in seq)for seq in tr],float)
            w=values(lambda r:weight(r,.75));early=values(lambda r:weight(r,.30));speed=values(lambda r:r['counts']['quick']/r['wall'])
            bs=values(lambda r:r['counts']['bases'])
            pp=100*w/n;tab[m]=pp,speed
            rec=dict(mode=typ,method=m,primary=np.mean(pp),secondary=np.mean(100*early/n),wt=np.mean(w),
                     quick_s=np.mean(speed),bases=np.mean(bs),lanes=1<<g,per_slot=1<<l,threshold=t,queue=q,ratio=a)
            rank.append((rec['primary'],rec['secondary'],m,rec))
        rank.sort();picks[typ]=rank[0][2]
        for j,(_,_,m,z)in enumerate(rank):
            out.append(dict(rank=j+1,**z))
            if j<4:print(typ,j+1,m,round(z['primary'],5),round(z['secondary'],5),round(z['quick_s']/1e6))
    mid=[]
    for i,(tag,groups)in enumerate([('all',stats['ball'])]+[('K%d_P%d'%(1<<k,1<<(g-k)),[m for m in stats['ball']if settings(m)[1:3]==(g,k)])for g,k in sorted({settings(s)[1:3]for s in stats['ball']})]):
        assert groups
        d0=[];d1=[]
        for m in groups:
            c='a-0-'+m[4:]
            x,q=tab[m];y,u=tab[c]
            d0.append(x-y);d1.append(np.log(q/u))
        X=np.array([np.mean(d0,axis=0),np.mean(d1,axis=0)]).T
        l,h=ci(X,strata,20000)
        mid.append(dict(group=tag,knobs=len(groups),H=len(names),delta=X[:,0].mean(),lo=l[0],hi=h[0],
                        speed=np.exp(X[:,1].mean()),speed_lo=np.exp(l[1]),speed_hi=np.exp(h[1])))
        print(tag,*(round(mid[-1][k],5) for k in ('delta','lo','hi','speed')))
    write('neighdev-picks',out);write('neighdev-group',mid)
    dest=Path('tables/neighdev-winners.json');s=json.dumps(picks,indent=2)+'\n'
    if dest.exists():assert s==dest.read_text()
    dest.write_text(s)
if __name__=='__main__':analyze()
