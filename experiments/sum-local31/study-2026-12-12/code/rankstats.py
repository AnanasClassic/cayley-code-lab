from pathlib import Path
import math,collections,statistics as st,csv,json,gzip,sys
from functools import lru_cache
import numpy as np
from panostats import sign,write
from coverstats import bootstrap,trial_data,paired_summary
from bandstats import verify,contrast
from twinstats import holm
from rankgen import MODES
import rankauditfix as rankaudit
from math import comb
# Independent integer recurrence with an active-merge counter. It does not
# scan the same windows of allowed ranks as the program.
@lru_cache(maxsize=2400)
def lower(m,t,mem=5000000):
    H=m-t+1;inf=10**100
    a=[[inf]*(H+1)for i in range(t)]
    a[0][H]=0
    for j in range(1,t):
        b=[[inf]*(H+1)for i in range(t)]
        for p in range(j+1):b[p][H]=a[p][H];b[p][0]=a[p][0]
        if max(j,t-j)<=8:
            L=[comb(j-1+x,j)for x in range(H+1)]
            R=[comb(m-j-y,t-j)for y in range(H+1)]
            for p in range(j):
                z=u=inf
                for y in range(H,-1,-1):
                    if y>0:
                        v=a[p][y]+L[y];z=min(z,v)
                        if L[y]<=mem:u=min(u,v)
                    if y<H:b[p+1][y]=min(b[p+1][y],(z if R[y]<=mem else u)+R[y])
        a=b
    return tuple(min(a[q][0]for q in range(1,min(t,p+1))) for p in range(1,t))
P=[('jointFree','joint3'),('priceFree','price3'),('jointFree4','joint4'),('overlap','pair')]
S=[('sweepFree','sweep3'),('histFree','hist3'),('soloFree','solo3'),('pair','pairThree'),('pair','solo3'),('pair','jointFree'),('overlap','overlapraw'),('concert','pair'),('concert','overlap'),('priceFree','pair'),('price3','pairThree'),('solo3','pairThree')]
def extra(label):
    root=Path('results',label)
    plan=json.load(open(root/'plan.json'));sec=plan['seconds']
    cases={v["id"]:v for v in plan["cases"]}
    by=collections.defaultdict(collections.Counter);detail=[];init=collections.Counter()
    for i,grp in enumerate(plan['groups']):
        rec=json.load(gzip.open(root/f"{i:05d}.json.gz"))
        name,seed,methods=grp
        fam=cases[name]['family'];meta=rec['records']
        for left,right in P+S:
            if left not in meta or right not in meta:continue
            u,v=meta[left],meta[right]
            exact=all(w['status']=='exact'and w['wall']<=sec for w in (u,v))
            def sequence(d):
                return [(w['sets'],w['b'],w['w'],[(s[0],s[1],s[5],s[12])for s in w['steps']])for w in d['windows']]
            same=u['after_probe']==v['after_probe'] and sequence(u)==sequence(v)
            m=collections.Counter()
            m.update(total=1,exact=int(exact),same=int(same),complete_identical=int(same and exact))
            if exact and same:
                D=[collections.Counter(),collections.Counter()]
                for j,d in enumerate((u,v)):
                    x=D[j]
                    x.update(time=d['wall'],kernel=d['kernel_time'],plan=d['plan_time'],warm=d['probe_time'])
                    for w in d['windows']:
                        for s in w['steps']:
                            if s[5]:continue
                            x.update(layers=1,terms=int(s[1]>=5),builds=s[6],queries=s[7],records=s[6]+s[7],tests=s[10],hits=s[9],visits=s[8])
                            if s[1]>=5:x.update(big=s[6]+s[7])
                        if 'image'in w:x.update(lift=w['image'][2])
                    for k,i0 in x.items():m[('l_'if j==0 else 'r_')+k]+=i0
                a,b=D
                if left in MODES or left=='pair':
                    for k in ('layers','tests','hits','terms','lift'):assert a[k]==b[k],(name,seed,k,a,b)
                m.update(active=bool(a['terms']),changed=bool(a['records']!=b['records']),smaller=int(a['records']<b['records']))
            for group in ('all',fam,'shifts' if fam in ('circulant','qc-dense','qc-sparse') else 'other'):by[left,right,group].update(m)
        for method in MODES:
            r=meta[method]
            for w in r['windows']:
                for k,s in enumerate(w['steps']):
                    j,t,mode,q,B,skipped,load,look,comp,match,tests,peak,cert,lo,timer=s
                    if t<5 or skipped:continue
                    m=len(w['sets'][j][3]);target=MODES.index(method)+50
                    lb=lower(m,t);p=3 if target%2 else t-1
                    if target==53:p=4
                    if q!=target:
                        assert q==37 and lb[p-1]>=10**100,(method,q,m,t,p,lb)
                    elif target not in (54,55):
                        assert lb[p-1]==load+look,(method,t,m,p,load+look,lb[p-1])
                    else:assert lb[p-1]<=load+look
                    detail.append(dict(name=name,seed=seed,family=fam,method=method,action=q,t=t,m=m,limit=p,fallback=int(q!=target),records=load+look,
                        lower=lb[p-1],unrestricted=lb[-1],matches=match,tests=tests,peak=peak))
    for (x,y,g),d in by.items():
        keys=['total','exact','same','complete_identical','active','changed','smaller']
        fields=['layers','terms','time','kernel','plan','warm','queries','builds','records','tests','hits','visits','big','lift']
        d=dict(left=x,right=y,group=g,**{k:d[k]for k in keys+[a+k for k in fields for a in ('l_','r_')]})
        if g=='all':print('trace',x,y,*[d[k]for k in keys],d['l_terms'],d['l_records'],d['r_records'],d['l_tests'],d['r_tests'],round(d['l_time'],3),round(d['r_time'],3))
        init[x,y,g]=d
    print('check',len(detail),sum(v['fallback']for v in detail),lower.cache_info())
    write(label+'-optimum',detail);write(label+'-traces',list(init.values()))
def primary(label):
    df=list(csv.DictReader(open('tables/'+label+'-comparisons.csv')))
    a=[v for v in df if v['group']=='all'and(v['method'],v['control'])in P]
    assert len(a)==4
    write(label+'-primary',holm(a))
    for r in a:print('primary',r['method'],r['control'],r['delta'],r['lo'],r['hi'],r['holm'])
if __name__=='__main__':
    label='rankhold';rows=verify(label,rankaudit)
    contrast(label,rows,P+S)
    extra(label);primary(label)
