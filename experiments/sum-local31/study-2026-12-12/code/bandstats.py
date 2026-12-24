from pathlib import Path
import math,collections,statistics as st,csv,json,gzip,sys
import numpy as np
from panostats import sign,write
from coverstats import bootstrap,trial_data,paired_summary
import exaudit,bandaudit,bandmac
def verify(label,app=bandaudit,mac=bandmac):
    old=exaudit.validate_case
    exaudit.validate_case=app.validate_case
    try:rows=trial_data(label)
    finally:exaudit.validate_case=old
    base={(r['name'],r['seed'],r['method']):r for r in rows}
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
            return ['J',a['w'],a['b'],a['sets'],a.get('orbit'),a.get('ballot'),a.get('contract')]
        for c1,c2 in [('overlap','overlapraw'),('overlap','pair'),('overlapall','bandall'),('cycleonly','cycleplain'),('cyclestrict','cyclepair'),('cyclepair','pair')]:
            if c2 not in rr or c1 not in rr:continue
            key=c1+'-'+c2;P,R=rr[c1],rr[c2];trials[key]+=1
            if P['after_probe']==R['after_probe']:agg[key,'warm']+=1
            if first(P)==first(R):agg[key,'first']+=1
            if len(P['windows'])==len(R['windows']) and all((a['sets'],a['w'])==(b['sets'],b['w'])for a,b in zip(P['windows'],R['windows'])):agg[key,'all_sets']+=1
        for m,v in rr.items():
            r=base[name,seed,m];wins=v.get('windows',[])
            used=0;both=0;allbands=0
            for j,w in enumerate(wins):
                for i,x in enumerate(w['steps']):
                    h,t,mode,q,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer=x
                    if mode!=10 or skipped:continue
                    ii,jj,num,fraction,*z=w['band'][str(i)]
                    u=w['sets'][h][3];p=len(u)
                    details.append(dict(name=name,seed=seed,family=r['family'],method=m,n=r['n'],k=r['k'],W=w['w'],b=w['b'],a=len(w['sets']),dual=w['e'],
                        cost=w['ns'],special=w['special'],window=j,step=i,m=p,t=t,first=ii,second=jj,all=math.comb(p,t),count=num,predicted=fraction,
                        records=build+look,checks=tests,time=timer))
                    used+=ii>=0;both+=jj>=0;allbands+=1
            r.update(cyclic_steps=sum(x['special']==5 for x in wins),orbit_steps=sum(x['special']==4 for x in wins),
                    options=len(v.get('extra_paths',[])),windows_selected=used,pairs=both,bands=allbands,kernel=v.get('kernel_time',0))
    checks=[dict(contrast=k,total=trials[k],**{key:agg[k,key]for key in('warm','first','all_sets')})for k in sorted(trials)]
    if details:write(label+'-choices',details)
    if checks:write(label+'-match-checks',checks)
    write(label+'-summary',rows)
    print('matched first',checks)
    for m in methods:
        v=[x for x in rows if x['method']==m]
        print('usage',m,*[sum(x[k]for x in v)for k in('cyclic_steps','orbit_steps','windows_selected','pairs','bands')])
    mac.replay(label)
    return rows
def contrast(label,rows,pairs):
    ans=[];cases=[];families={r['name']:r['family']for r in rows}
    seeds=sorted({r['seed']for r in rows});methods=sorted({r['method']for r in rows});names=sorted(families)
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    H=collections.defaultdict(list)
    for h in names:
        H['all'].append(h)
        H[families[h]].append(h)
        H['symmetric' if families[h]in ('circulant','qc-dense','qc-sparse') else 'general'].append(h)
        H['n>=140' if by[h,seeds[0],methods[0]]['n']>=140 else 'n<140'].append(h)
    def values(h,m):
        q=[by[h,s,m]for s in seeds]
        return [st.mean(r[a]for r in q)for a in ('time','solved','compute','prep','projected_words','builds','queries')]+[st.mean(math.log(r['time'])for r in q)]
    stats={(h,m):values(h,m)for h in names for m in methods}
    for group,hs in H.items():
        wide=group in ('all','general','symmetric','n>=140','n<140')
        for a,b in pairs:
            if a not in methods or b not in methods:continue
            A=np.array([stats[h,a] for h in hs]);B=np.array([stats[h,b] for h in hs])
            r=A-B;win=sum(r[:,0]<-1e-14);loss=sum(r[:,0]>1e-14)
            lo,hi=bootstrap(r[:,(0,1,7)],[families[h]for h in hs],20000 if wide else 2000)
            p=sign(r[:,0]) if group=='all' else None
            i=int(r[:,0].argmin());rr=np.delete(r,i,axis=0)
            rec=dict(group=group,H=len(hs),method=a,control=b,seeds=len(seeds),seconds=A[:,0].mean(),control_s=B[:,0].mean(),delta=r[:,0].mean(),
                    lo=lo[0],hi=hi[0],p=p,solved=round(sum(A[:,1])*len(seeds)),control_solved=round(sum(B[:,1])*len(seeds)),success_lo=lo[1],success_hi=hi[1],
                    ratio=B[:,0].mean()/A[:,0].mean(),geo=np.exp(-r[:,-1].mean()),geo_lo=np.exp(-hi[-1]),geo_hi=np.exp(-lo[-1]),
                    W=win,T=len(hs)-win-loss,L=loss,excluded=hs[i],delta_no_top=rr[:,0].mean(),geo_no_top=np.exp(-rr[:,-1].mean()),
                    avg_work=A[:,4].mean(),control_work=B[:,4].mean(),avg_records=A[:,5:7].sum()/len(hs),control_records=B[:,5:7].sum()/len(hs))
            ans.append(rec)
            if group=='all':
                print(group,a,b,*[round(rec[k],5)for k in ('seconds','control_s','delta','lo','hi','geo','delta_no_top')],win,loss,rec['solved'],rec['control_solved'],round(p,6))
                for i,h in enumerate(hs):
                    cases.append(dict(method=a,control=b,name=h,family=families[h],seconds=A[i,0],control_s=B[i,0],delta=r[i,0],geo=math.exp(-r[i,-1])))
    write(label+'-comparisons',ans);write(label+'-delta',cases)
if __name__=='__main__':
    for label in sys.argv[1:]:
        data=verify(label)
        pairs=[('overlap','pair'),('overlap','overlapraw'),('overlapall','bandall'),('overlapall','pair'),('overlap','pairDP'),('overlap','pairThree'),
               ('overlapraw','pair'),('cycleonly','cycleplain'),('cycleonly','pair'),('cycleonly','orbdual'),('cyclepair','pair'),
               ('cyclestrict','orbdual'),('cyclepair','cyclestrict'),('cyclepair','cycleonly'),('cyclepair','pairThree')]
        contrast(label,data,pairs)
