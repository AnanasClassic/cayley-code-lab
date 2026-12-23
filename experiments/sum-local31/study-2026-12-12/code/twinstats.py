from pathlib import Path
import math,collections,statistics as st,csv,json,gzip,sys
import numpy as np
from panostats import sign,write
from coverstats import bootstrap,trial_data,paired_summary
import exaudit,twinaudit,twinmac
from twingen import MODES
def verify(label):
    old=exaudit.validate_case
    exaudit.validate_case=twinaudit.validate_case
    try:rows=trial_data(label)
    finally:exaudit.validate_case=old
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    visits=collections.Counter();details=[];methods=sorted({x['method']for x in rows})
    agg=collections.Counter();trials=collections.Counter();comparison=[]
    for f in sorted(Path('results',label).glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group'];rr=u['records']
        def first(r):
            if not r['seq']:return None
            if r['seq'][0]=='P':
                a=r['plans'][0]
                return ['P',a['w'],a['b'],a['sets']]
            a=r['windows'][0]
            return ['J',a['w'],a['b'],a['sets'],a.get('orbit'),a.get('contract')]
        for c1,c2 in [('pair','pairThree'),('pair','pairOne'),('pair','pairDP'),('orbdual','pairnull'),('adapt','faces'),('adapt','linear'),('pairnull','pair')]:
            if c2 not in rr or c1 not in rr:continue
            key=c1+'-'+c2;P,R=rr[c1],rr[c2];trials[key]+=1
            if P['after_probe']==R['after_probe']:agg[key,'warm']+=1
            if first(P)==first(R):agg[key,'first']+=1
            if P['comparison'][:1]==R['comparison'][:1]:agg[key,'proposal']+=1
            if len(P['windows'])==len(R['windows']) and all((a['sets'],a['w'])==(b['sets'],b['w'])for a,b in zip(P['windows'],R['windows'])):agg[key,'all_sets']+=1
        for m,v in rr.items():
            r=by[name,seed,m];wins=v.get('windows',[])
            for j,w in enumerate(wins):
                orb=w.get('orbit',[None]*6);im=w.get('image',[None]*5)
                for dec in w.get('decision',{}).values():visits[m,dec[0]]+=1
                details.append(dict(name=name,seed=seed,family=r['family'],method=m,n=r['n'],k=r['k'],W=w['w'],b=w['b'],a=len(w['sets']),dual=w['e'],
                    cost=w['ns'],special=w['special'],window=j,period=orb[0],slack=orb[1],image_dim=orb[2],rk=orb[3],parity=orb[4],patterns=orb[5],
                    visits=im[0],accepted=im[1],checked=im[2],seconds=r['time'],improved=r['d']!=r['probe_d']))
            for W,z,X,Y,G,K,T in v.get('comparison',[]):
                comparison.append(dict(name=name,seed=seed,method=m,W=W,period=z,strict=X,candidate=Y,gap=G,rk=K,patterns=T))
    checks=[dict(contrast=k,total=trials[k],**{key:agg[k,key]for key in('warm','first','all_sets','proposal')})for k in sorted(trials)]
    write(label+'-choices',details);write(label+'-match-checks',checks)
    if comparison:write(label+'-proposals',comparison)
    write(label+'-joins',[dict(method=m,action=n,count=u)for (m,n),u in sorted(visits.items())])
    print('matched first',checks)
    for m in methods:
        v=[x for x in details if x['method']==m and x['period']]
        if v:print('orbit',m,len(v),sum(x['slack']<0 for x in v),sum(x['slack']>=0 for x in v),sum(x['visits']!=None for x in v),sum(x['checked']or 0 for x in v))
    paired_summary(label,rows,'pair')
    twinmac.replay(label)
    return rows
def contrast(label,rows):
    ans=[];cases=[];families={r['name']:r['family']for r in rows}
    seeds=sorted({r['seed']for r in rows});methods=sorted({r['method']for r in rows});names=sorted(families)
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    H=collections.defaultdict(list)
    for h in names:
        H['all'].append(h)
        H[families[h]].append(h)
        if label=='twinhold':
            H['symmetric' if families[h]in ('circulant','qc-dense','qc-sparse') else 'general'].append(h)
            if families[h]in ('dense','bernoulli','planted','even','self-dual'):H['dense5'].append(h)
        else:
            H['n>=140' if by[h,seeds[0],'pair']['n']>=140 else 'n<140'].append(h)
    matched=[('pair',m)for m in methods if m!='pair']+[('pairnull','orbdual'),('orbdual','orbbasic'),('orbbasic','adapt'),('adapt','faces'),('adapt','linear'),('adapt','steady'),('eqadapt','adapt')]
    def values(h,m):
        q=[by[h,s,m]for s in seeds]
        return [st.mean(r[a]for r in q)for a in ('time','solved','compute')]+[st.mean(math.log(r['time'])for r in q)]
    stats={(h,m):values(h,m)for h in names for m in methods}
    for group,hs in H.items():
        wide=group in ('all','general','symmetric','dense5','n>=140','n<140')
        for a,b in matched:
            if a not in methods or b not in methods:continue
            A=np.array([stats[h,a] for h in hs]);B=np.array([stats[h,b] for h in hs])
            r=A-B;win=sum(r[:,0]<-1e-14);loss=sum(r[:,0]>1e-14)
            lo,hi=bootstrap(r,[families[h]for h in hs],20000 if wide else 2000)
            p=sign(r[:,0]) if group=='all' else None
            i=int(r[:,0].argmin());rr=np.delete(r,i,axis=0)
            rec=dict(group=group,H=len(hs),method=a,control=b,seeds=len(seeds),seconds=A[:,0].mean(),control_s=B[:,0].mean(),delta=r[:,0].mean(),
                    lo=lo[0],hi=hi[0],p=p,solved=round(sum(A[:,1])*len(seeds)),control_solved=round(sum(B[:,1])*len(seeds)),success_lo=lo[1],success_hi=hi[1],
                    ratio=B[:,0].mean()/A[:,0].mean(),geo=np.exp(-r[:,3].mean()),geo_lo=np.exp(-hi[3]),geo_hi=np.exp(-lo[3]),
                    W=win,T=len(hs)-win-loss,L=loss,excluded=hs[i],delta_no_top=rr[:,0].mean(),geo_no_top=np.exp(-rr[:,3].mean()))
            ans.append(rec)
            if wide and group in ('all','general','symmetric')and (a=='pair' and b in ('orbdual','pairnull','pairThree','steady','pairDP','pairEq','adapt','pairOne')or (a,b)in [('adapt','faces'),('orbdual','orbbasic')]):
                print(group,a,b,*[round(rec[k],5)for k in ('delta','lo','hi','geo','delta_no_top')],win,loss,rec['solved'],rec['control_solved'],p)
            if group=='all':
                for i,h in enumerate(hs):
                    cases.append(dict(method=a,control=b,name=h,family=families[h],seconds=A[i,0],control_s=B[i,0],delta=r[i,0],geo=math.exp(-r[i,3])))
    write(label+'-comparisons',ans);write(label+'-delta',cases)
def holm(rows,key='p'):
    a=sorted(rows,key=lambda x:float(x[key]));u=0.
    for j,r in enumerate(a):
        u=max(u,min(1.,(len(a)-j)*float(r[key])));r['holm']=u
    return rows
def primary():
    out=[]
    for label,b in [('twinhold','steady'),('twinhold','pairThree'),('orbitrep','orbdual')]:
        file=Path('tables',label+'-comparisons.csv')
        if not file.exists():return
        r=[x for x in csv.DictReader(open(file))if x['group']=='all'and x['method']=='pair'and x['control']==b]
        assert len(r)==1;out.append(dict(test=label,**r[0]))
    write('twin-primary',holm(out))
    for r in out:print('primary',r['test'],r['control'],r['delta'],r['lo'],r['hi'],r['holm'])
if __name__=='__main__':
    for label in sys.argv[1:]or ['twinhold']:contrast(label,verify(label))
    primary()
