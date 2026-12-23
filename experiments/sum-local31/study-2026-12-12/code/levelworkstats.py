"""Matrix-level paired effects at fixed and elapsed budgets.
The invariant checks refer to counters, not to distinct candidate words.
"""
from panostats import load,ci,sign,write,weight
from statistics import mean,median
import numpy as np,collections
def check():
    label='levelwork'
    plan,H,ms,seeds,rows=load(label)
    wall=plan['seconds'];B=plan['rounds']
    out=[];x={};trace={};batches={};pos={};initial={}
    for r in rows:
        m=r['method'];key=r['name'],r['seed'];h,s=key;case=H[h]
        j,g=m.split('-');k=case['k'];L=min(256,k//2);a=r['counts']
        log=a['record']
        fixed=next(t for t in log if t[:2]==['F','fixed'])
        ctr=dict(zip('bases proposals admissible swaps adds queries quick checks wt'.split(),map(int,fixed[2:-1])))
        mode,hit,empty,digest=map(int,next(t[2:]for t in log if t[:2]==['F','same']))
        setup=k*(k+1)//2
        c=ctr['checks']-setup;kin=('hit','all','common').index(j)
        assert mode==kin and a['checks']>=ctr['checks'] and ctr['bases']==B==4096
        q=B*(k-L)*(k-L-1)//2
        assert q==ctr['quick']==ctr['queries']and B*L*(L-1)//2==ctr['adds'] and ctr['proposals']==524160
        trials=(ctr['proposals'],ctr['admissible'],ctr['swaps'])
        assert trace.setdefault((h,s,g),trials)==trials
        assert trials[0]>=trials[1]>=trials[2]
        if mode:
            assert c==q==hit+empty and batches.setdefault((h,s,g),(hit,empty))==(hit,empty)
            assert pos.setdefault(key,digest)==digest and a['checks']==setup+a['queries']
        records=[t for t in log if t[0]=='U'];v=[]
        assert len(records)==len(r['events'])
        start=[];last=0
        for t,e in zip(records,r['events']):
            time=float(t[1]);b=int(t[4]);n=int(t[5]);w=int(t[2])
            assert time==e[0] and w==e[1] and last<n<=a['checks']
            assert (b<=B)==(n<=ctr['checks'])
            last=n
            if b==0:start.append([w,n,e[2]])
            if b<=B:v.append(w)
        assert start and initial.setdefault(key,start)==start
        assert min(v)==ctr['wt']
        z=weight(r,wall)
        rec=dict(name=h,family=case['family'],n=case['n'],k=k,J=case['J'],L=case['L'],z=case['z'],seed=s,
                 method=m,**ctr,wall_w=z,s1=weight(r,1),elapsed=float(fixed[-1]),initial=start[-1][0],
                 calls=c,addressed=hit,vacant=empty,zero_rate=empty/q if mode else None,job=r['job'],cpu=r['cpu'])
        out.append(rec);x[h,s,m]=rec
    write(label+'-runs',out)
    names=sorted(H);allgroups={'all':names,'J3':[h for h in names if H[h]['J']==3],'J4+':[h for h in names if H[h]['J']>3]}
    for h,o in H.items():
        for gg in [o['family'],'J%dL%d'%(o['J'],o['L'])]:allgroups.setdefault(gg,[]).append(h)
    totals=[];contrasts=[];detail=[]
    for f in ('wt','wall_w','s1'):
        for h in names:
            d={m:mean(x[h,s,m][f]for s in seeds)for m in ms}
            detail.append(dict(name=h,family=H[h]['family'],n=H[h]['n'],J=H[h]['J'],L=H[h]['L'],metric=f,**d))
        for g,sel in allgroups.items():
            if g!='all'and f=='s1':continue
            pv={m:np.array([[x[h,s,m][f]for s in seeds]for h in sel])for m in ms}
            effects={}
            for j in ('all','common','hit'):
                v=pv[j+'-log']
                for comp in ('rich','corr','zero'):effects[j+'-'+comp]=v-pv[j+'-'+comp]
            effects['common-vs-all']=effects['common-rich']-effects['all-rich']
            effects['hit-vs-all']=effects['hit-rich']-effects['all-rich']
            effects['common-log-vs-hit']=pv['common-log']-pv['hit-log']
            effects['all-log-vs-hit']=pv['all-log']-pv['hit-log']
            effects['all-log-vs-common']=pv['all-log']-pv['common-log']
            vv=list(effects)
            d=np.array([effects[k].mean(axis=1)for k in vv]).T
            strata=[(H[h]['family'],H[h]['J'],H[h]['L'])for h in sel]
            lo,hi=ci(d,strata,20000 if g in ('all','J3','J4+')else 4000)
            for i,contrast in enumerate(vv):
                a=d[:,i]
                pt=dict(group=g,H=len(sel),metric=f,contrast=contrast,delta=a.mean(),lo=lo[i],hi=hi[i],
                       wins=int((a<0).sum()),ties=int((a==0).sum()),losses=int((a>0).sum()))
                if contrast=='all-rich'and f=='wt'and g=='all':pt['p_sign']=sign(a)
                contrasts.append(pt)
                if g=='all' and f!='s1' and (contrast.endswith(('rich','corr'))or 'vs-all'in contrast):
                    print(f,contrast,*(round(pt[k],4)for k in ('delta','lo','hi','wins','ties','losses')),flush=True)
            for m in ms:
                a=[x[h,s,m]for h in sel for s in seeds]
                totals.append(dict(group=g,metric=f,H=len(sel),method=m,weight=pv[m].mean(),runs=len(a),
                               elapsed=mean(q['elapsed']for q in a),median=median(q['elapsed']for q in a),
                               calls=mean(q['calls']for q in a),vacancy=mean(q['zero_rate']for q in a)if a[0]['zero_rate']is not None else None,
                               accepted=mean(q['swaps']for q in a),beyond=sum(q['elapsed']>wall for q in a)))
    write(label+'-matrix',detail);write(label+'-effects',contrasts);write(label+'-totals',totals)
if __name__=='__main__':check()
