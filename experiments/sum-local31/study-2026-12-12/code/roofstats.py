from pathlib import Path
import json,gzip,statistics as st,collections,sys,math
import roofaudit,coverstats
from panostats import write,sign
import numpy as np
def get(label='roofdev',primary='orbfull',check=True):
    import exaudit
    past=exaudit.validate_case
    try:
        exaudit.validate_case=roofaudit.validate_case
        rows=coverstats.trial_data(label)
    finally:
        exaudit.validate_case=past
    coverstats.paired_summary(label,rows,primary)
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    visits=collections.Counter();details=[];methods=sorted({x['method']for x in rows})
    for f in sorted(Path('results',label).glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group']
        for m,v in u['records'].items():
            r=by[name,seed,m];wins=v.get('windows',[])
            for j,w in enumerate(wins):
                orb=w.get('orbit',[None]*6);im=w.get('image',[None]*5)
                for dec in w.get('decision',{}).values():visits[m,dec[0]]+=1
                details.append(dict(name=name,seed=seed,family=r['family'],method=m,n=r['n'],k=r['k'],W=w['w'],b=w['b'],a=len(w['sets']),dual=w['e'],
                    cost=w['ns'],special=w['special'],window=j,period=orb[0],slack=orb[1],image_dim=orb[2],rk=orb[3],parity=orb[4],patterns=orb[5],
                    visits=im[0],accepted=im[1],checked=im[2],seconds=r['time'],improved=r['d']!=r['probe_d']))
    if details:write(label+'-choices',details)
    print('orbit stats, total, strict, slack, verified images, lifted')
    for m in methods:
        v=[x for x in details if x['method']==m and x['period']]
        if v:print(m,len(v),sum(x['slack']<0 for x in v),sum(x['slack']>=0 for x in v),sum(x['visits']!=None for x in v),sum(x['checked']or 0 for x in v))
    print('actual geometry',sorted(visits.items()),flush=True)
    contrasts=[];seeds=sorted(set(x['seed']for x in rows))
    for group in ('all','symmetry','general','symmetry_other_order','nonduplicate','dense_only'):
        names={r['name']:r['family'] for r in rows if (group=='all' or
          (group=='symmetry' and r['family'] in ('circulant','qc-dense','qc-sparse','cyclic','cyclic-short'))or
          (group=='general' and r['family'] not in ('circulant','qc-dense','qc-sparse','cyclic','cyclic-short'))or
          (group=='symmetry_other_order' and r['family'] in ('qc-scrambled','cyclic-scrambled'))or
          (group=='nonduplicate' and r['family']!='repeated')or
          (group=='dense_only'and r['family']in('dense','even','self-dual','bernoulli','planted','BCH-short')))}
        if not names:continue
        matched=[('orbfull','eqadapt'),('orbfull','fastthree'),('orbslack','orbdual'),('orbdual','orbbasic'),('orbbasic','adapt'),('adapt','faces'),('adapt','cheap'),('adapt','newprice'),('adapt','oldplus'),('oldplus','steady'),('oldprice','steady'),('newprice','oldprice'),('eqadapt','adapt'),('orbfull','steady')]
        matched+= [(primary,m)for m in methods if m!=primary]
        h=list(names)
        for a,b in dict.fromkeys(matched):
            if a not in methods or b not in methods:continue
            def values(n,x):
                d=[by[n,s,x]for s in seeds]
                return np.array([st.mean(y[c]for y in d)for c in ('time','solved')]+[st.mean(math.log(y['time'])for y in d)])
            M=np.stack([values(n,a)for n in h]);B=np.stack([values(n,b)for n in h])
            X=M-B;lo,hi=coverstats.bootstrap(X,[names[n]for n in h])
            pv=sign(X[:,0])if group in ('all','symmetry','general')else None
            win=np.count_nonzero(X[:,0]<-1e-14);loss=np.count_nonzero(X[:,0]>1e-14)
            z=dict(group=group,H=len(h),seed_count=len(seeds),method=a,control=b,seconds=M[:,0].mean(),control_s=B[:,0].mean(),rate=M[:,1].mean(),control_rate=B[:,1].mean(),
                   diff=X[:,0].mean(),lo=lo[0],hi=hi[0],delta_success=X[:,1].mean(),success_lo=lo[1],success_hi=hi[1],geo=np.exp(-X[:,2].mean()),geo_lo=np.exp(-hi[2]),geo_hi=np.exp(-lo[2]),
                   p=pv,W=win,T=len(h)-win-loss,L=loss)
            contrasts.append(z)
            if group in ('symmetry','general') and (a,b)in matched[:14]:
                print(group,a,b,*[round(z[k],4)for k in('seconds','control_s','diff','lo','hi','geo')],str(win)+'/'+str(len(h)))
    write(label+'-matched',contrasts)
    if check:
        import roofmac
        roofmac.replay(label)
if __name__=='__main__':get(*sys.argv[1:])
