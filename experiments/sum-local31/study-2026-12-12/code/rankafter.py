"""Diagnostics chosen after seeing RANKHOLD. Always report full restricted means first."""
import json,gzip,collections,statistics,math,csv
from pathlib import Path
from panostats import write
import numpy as np
from coverstats import bootstrap
src='rankhold';root=Path('results',src)
groups=[('jointFree','joint3'),('jointFree4','joint4'),('priceFree','price3'),('overlap','pair'),('histFree','hist3'),('sweepFree','sweep3')]
def proof():
    plan=json.load(open(root/'plan.json'));sec=plan['seconds'];cases={v['id']:v for v in plan['cases']}
    data=collections.defaultdict(list)
    for i,grp in enumerate(plan['groups']):
        rec=json.load(gzip.open(root/f"{i:05d}.json.gz"))
        name,seed,methods=grp
        fam=cases[name]['family'];meta=rec['records']
        def first(r):
            if not r['seq']:return []
            if r['seq'][0]=='P':return r['plans'][0]['sets']
            return r['windows'][0]['sets']
        for left,right in groups:
            a,b=meta[left],meta[right]
            done=all(x['status']=='exact' and x['wall']<=sec for x in (a,b))
            def t(x):return min(sec,x['wall'])if x['status']=='exact'else sec
            data[left,right,name].append(dict(name=name,fam=fam,seed=seed,first=int(first(a)==first(b)),warm=int(a['after_probe']==b['after_probe']),
              complete=int(done),X=t(a),Y=t(b),d=t(a)-t(b),
              count=sum((not y[5]and y[1]>=5)for w in a['windows']for y in w['steps'])))
    out=[]
    for l,r in groups:
        rows=[data[l,r,name] for name in sorted(cases)]
        print(l,r,'first',sum(i['first']for g in rows for i in g),'warm',sum(i['warm']for g in rows for i in g))
        for group,q in [('all',rows),('solved-all',[a for a in rows if all(i['complete'] for i in a)]),('some-merge',[a for a in rows if any(i['count']for i in a)]),
                        ('no-merge',[a for a in rows if not any(i['count']for i in a)])]:
            A=np.array([[statistics.mean(v[key]for v in g)for key in('X','Y','d')]for g in q])
            if not A.size:continue
            families=[g[0]['fam']for g in q];F=set(families);x,y,d=A.T
            lower,upper=bootstrap(A,families)
            lofo=[np.mean(d[[s!=f for s in families]])for f in F]
            ratio=np.exp(np.log(y/x).mean())
            k=math.ceil(len(d)/20)
            u=dict(method=l,other=r,group=group,H=len(q),mx=x.mean(),my=y.mean(),d=d.mean(),lo=lower[2],hi=upper[2],
                    med_ms=np.median(d)*1e3,gm=ratio,wins=int(sum(d<0)),losses=int(sum(d>0)),
                    lofo_max=max(lofo),lofo_min=min(lofo),trim_both=np.mean(np.sort(d)[k:-k]))
            print(u['group'],len(d),*(round(u[v],6)for v in ('d','lo','hi','med_ms','gm','lofo_max','lofo_min','trim_both')))
            out.append(u)
    write(src+'-sensitivity',out)
if __name__=='__main__':proof()
