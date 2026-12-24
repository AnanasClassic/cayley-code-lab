"""Predeclared public test metrics. Reference never enters the search process."""
import csv,math,sys,collections,statistics,random
import numpy as np
from ghextstats import targets
from compareresults import P,analyze,dump
from qpanel import STIM
times=[.01,.03,.1,.3,1,3,10,30,60,120]
def group(x):
    return {'all171':True,'exact153':x['typ']=='exact','paper130':x['article'] and x['typ']=='exact',
            'plus23':not x['article'] and x['typ']=='exact','bound10':x['typ']=='bound','open8':x['typ']=='best',
            'old67':x['old'],'outside104':not x['old'],'exact_outside':not x['old']and x['typ']=='exact'}
def make_x(A,records):
    items=[]
    for r in records:
        i=r['name'];h=A[i];t=h['target'];e=r['events'];x=r['weight']
        if x and h['typ']=='exact':assert x>=t,(r['method'],i,x,t)
        first=next((v for v,w,s in e if w<=t and v<=120),None)
        assert bool(first)==bool(x and x<=t)
        items.append(dict(**h,method=r['method'],seed=r['seed'],weight=x,missing=int(x is None),hit=int(bool(first)),below=int(bool(x and x<t)),
           gap=x-t if x else None,first_hit=first,capped=first if first else 120.,ratio=100*(x or (h['n']+1))/h['n']))
    return items
def summary(A,items):
    ids=list(A);tags=sorted(set(x['method']for x in items));D=collections.defaultdict(list)
    for r in items:D[r['name'],r['method']].append(r)
    block=[];curves=[]
    for g in group(A[ids[0]]):
        ix=[i for i in ids if group(A[i])[g]]
        for m in tags:
            per=[D[i,m]for i in ix];ns=1 if m in STIM else 3
            assert len(per)==len(ix) and all(len(r)==ns for r in per)
            flat=[x for r in per for x in r];words=[r for r in flat if r['weight']]
            hits=sum(x['hit']for x in flat)
            entry=dict(stratum=g,method=m,H=len(ix),starts=ns,runs=len(flat),hit=hits,hit_rate=hits/len(flat),missing=len(flat)-len(words),
                     all_hit=sum(all(x['hit']for x in r)for r in per),any_hit=sum(any(x['hit']for x in r)for r in per),
                     mean_time=statistics.fmean(x['capped']for x in flat),mean_normalized=statistics.fmean(x['ratio']for x in flat),
                     strict=sum(x['below']for x in words),weight=statistics.fmean(x['weight']for x in words)if words else None,
                     excess=statistics.fmean(x['gap']for x in words)if words else None)
            block.append(entry)
            for t in times:
                ht=sum(bool(x['first_hit']and x['first_hit']<=t)for x in flat)
                curves.append(dict(stratum=g,method=m,seconds=t,runs=len(flat),hits=ht,hit_rate=ht/len(flat),
                    mean_time=statistics.fmean(min(x['capped'],t)for x in flat)))
            if g=='exact153':print(m,len(ix),hits,len(flat),entry['missing'],entry['all_hit'],entry['any_hit'],round(entry['mean_time'],4))
    return block,curves,D
def boot(A,D):
    r=np.random.default_rng(116398);out=[];tags=sorted(set(m for i,m in D))
    for g in ['exact153','paper130','plus23','bound10','open8','all171']:
        ix=[i for i in A if group(A[i])[g]]
        groups=collections.defaultdict(list)
        for k,i in enumerate(ix):groups[A[i]['group']].append(k)
        stats=[]
        for i in ix:
            vals=[[statistics.fmean(u[f] for u in D[i,m])for f in ('hit','capped','ratio')]for m in tags]
            stats.append(vals)
        val=np.array(stats);dif=val[:,tags.index('local'):tags.index('local')+1,:]-val
        dif[np.abs(dif)<1e-12]=0
        means=dif.mean(axis=0)
        boot=np.zeros((20000,len(tags)*3))
        for members in groups.values():
            k=len(members)
            boot+=r.multinomial(k,[1/k]*k,size=20000)@dif[members].reshape(k,-1)
        lo,hi=np.percentile(boot.reshape(20000,len(tags),3)/len(ix),[2.5,97.5],axis=0)
        for j,m in enumerate(tags):
            if m=='local':continue
            for b,key in enumerate(('hit','capped','ratio')):
                d=dif[:,j,b]*(1 if b else -1)
                out.append(dict(stratum=g,method='local',other=m,H=len(ix),metric=key,delta=means[j,b],lo=lo[j,b],hi=hi[j,b],wins=sum(d<0),losses=sum(d>0),ties=sum(d==0)))
    return out
def report():
    _,A=targets()
    pl,info,runs,other=analyze('web171')
    assert set(A)==set(info) and pl['seconds']==120.
    items=make_x(A,runs);block,curves,D=summary(A,items)
    C=boot(A,D)
    for file,L in [('runs',items),('main',block),('curves',curves),('pairs',C)]:dump('tables/public-'+file+'.csv',L)
if __name__=="__main__":report()
