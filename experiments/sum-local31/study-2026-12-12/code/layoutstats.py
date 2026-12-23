from layoutaudit import audit
from collections import defaultdict
from panostats import ci,write
from math import log,exp,comb
import numpy as np
from pathlib import Path
import json
def compare():
    def signature(label):
        p=json.load(open('results/'+label+'/plan.json'))
        return {(v['name'],v['seed'],x['t']):x['U']for v in p['groups']for x in v['views']}
    assert signature('mergehold')==signature('layout')
    rows=audit('layout');T=defaultdict(dict)
    for r in rows:T[r['build'],r['name'],r['seed'],r['t']][r['method']]=r
    assert len(T)==2560
    for v in T.values():
        for key in ('vol','three','one'):
            a=v['sweep-'+key];b=v['hist-'+key]
            for col in ('builds','probes','peak','matches','d','cuts','joins','tests'):assert a[col]==b[col]
            for pref in ['sweep-','hist-']:
                o=v[pref+'orient-'+key]
                assert o['cuts']==a['cuts'] and o['records']==a['records']
                assert v[pref+'vol']['records']<=v[pref+'three']['records']<=v[pref+'one']['records']
                assert o['ns']<=v[pref+key]['ns']*(1+1e-10)
            assert a['optimum']==1 or key!='vol'
        for method,r in v.items():
            assert r['hist']==(r['joins']if method.startswith('hist-')else 0)
            for u,w,q in zip(map(int,r['cuts'].split()),list(map(int,r['cuts'].split()))[1:],map(int,r['acts'].split())):
                if u>0 and w<r['m']-r['t']+1:assert q//2==int(method.startswith('hist-'))
    contrasts=[];detail=[]
    for arch in ['native','scalar']:
        for group in ('all','5','6','7','8','other','repeated','odd','even'):
            for pref in ('sweep-','hist-'):
                pairs=[('vol','three'),('vol','one'),('orient-vol','orient-three'),('orient-vol','fit-three'),('vol','fit-three'),
                       ('orient-vol','vol'),('orient-three','three'),('fit-three','orient-three')]
                for a,b in pairs:
                    agg=defaultdict(list);sums=np.zeros(4)
                    for (build,h,s,t),v in T.items():
                        if arch!=build:continue
                        x=v[pref+a];y=v[pref+b];f=x['family']
                        if group not in ('all',str(t),'repeated'if f=='repeated'else 'other','odd' if t%2 else 'even'):continue
                        agg[h,f].append([log(y[q]/x[q])for q in ('wall','cpu','records','peak','encounters')])
                        sums+=np.array([x['wall'],y['wall'],x['records'],y['records']])
                    H=np.array([np.mean(lst,axis=0)for lst in agg.values()])
                    ratio=np.exp(H.mean(axis=0));lo,hi=np.exp(ci(H,[k[1]for k in agg],20000))
                    w=sum(H[:,0]>0);l=sum(H[:,0]<0)
                    contrasts.append(dict(arch=arch,group=group,layout=pref[:-1],primary=a,control=b,H=len(H),layers=sum(map(len,agg.values())),ratio=ratio[0],lo=lo[0],hi=hi[0],W=w,T=len(H)-w-l,L=l,
                         sum_ratio=sums[1]/sums[0],s=sums[0],control_s=sums[1],cpu=ratio[1],records=ratio[2],sum_records=sums[3]/sums[2],peak=ratio[3],encounters=ratio[4]))
                    if group=='all':
                        print(arch,pref,a,b,*np.round([ratio[0],lo[0],hi[0],sums[1]/sums[0],ratio[2],ratio[3],ratio[4]],5),w,l)
                        for (name,fam),row in zip(agg,H):detail.append(dict(arch=arch,layout=pref[:-1],primary=a,control=b,name=name,family=fam,log_time=row[0],log_records=row[2]))
    write('layout-contrast',contrasts);write('layout-matrices',detail)
if __name__=='__main__':compare()
