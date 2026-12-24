"""Predeclared matrix-level paired analysis of the common sparse kernels."""
import numpy as np
from panostats import load,ci,sign,write,weight
from collections import defaultdict
from statistics import mean,median
def analyze():
    p,meta,ms,seeds,rows=load('energetic')
    cap=p['seconds'];B=p['rounds']
    names=sorted(meta);details=[];units=[];totals=[];effects=[];V={};counters={}
    probes={}
    for row in rows:
        h,s,m=row['name'],row['seed'],row['method']
        H=meta[h];k=H['k'];left=min(k//2,256);right=k-left
        c=row['counts'];cur=c['record'];rec=[d for d in cur if d[0]=='U']
        fixed=next(z for z in cur if z[:2]==['F','fixed'])
        a=dict(zip('bases proposed legal accepted inserts queries quick checks w'.split(),map(int,fixed[2:-1])))
        assert a['bases']==B and a['proposed']==(B-(B-1)//2048)*128==524160
        assert a['inserts']==B*left*(left-1)//2 and a['queries']==a['quick']==B*right*(right-1)//2
        assert a['proposed']>=a['legal']>=a['accepted'] and c['bases']>=B and c['checks']>=a['checks']
        prior=(a['inserts'],a['queries'],a['quick'],a['proposed'])
        assert probes.setdefault((h,s),prior)==prior
        assert len(rec)==len(row['events'])
        for (t,w,u),r in zip(row['events'],rec):
            assert t==float(r[1])and w==int(r[2])and int(r[4])<=c['bases']and int(r[5])<=c['checks']
            if int(r[4])<=B:assert int(r[5])<=a['checks']and t<=float(fixed[-1])+1e-9
        rscore=min(int(x[2])for x in rec if int(x[4])<=B)
        assert rscore==a['w']==weight(row,float(fixed[-1])+1e-10)
        timeweight=weight(row,cap)
        tau=float(fixed[-1])
        metrics=dict(fixed=rscore,wall=timeweight,early=min(int(x[2])for x in rec if int(x[4])<=1024),s1=weight(row,1.))
        for z,w in metrics.items():V[h,s,m,z]=w
        points=dict(name=h,family=H['family'],n=H['n'],k=k,J=H['J'],L=H['L'],z=H['z'],seed=s,method=m,
                    **a,**metrics,accept=a['accepted']/a['proposed'],paid=tau,elapsed=row['wall'],cpu=row['cpu'],job=row['job'])
        details.append(points);counters[h,s,m]=points
    groups={'all':names,'irregular-degree':[h for h in names if meta[h]['family']in ('mild','cols','rows','both','tails','strong')],
            'regular-degree':[h for h in names if meta[h]['family']in ('short','switched','QC','layered')]}
    for h in names:
        a=meta[h]
        for g in [a['family'],'J%dL%d'%(a['J'],a['L'])]:groups.setdefault(g,[]).append(h)
    primary='e-log'
    for metric in ('fixed','wall','early','s1'):
        for h in names:
            d={m:mean(V[h,s,m,metric]for s in seeds)for m in ms}
            units.append(dict(name=h,family=meta[h]['family'],n=meta[h]['n'],J=meta[h]['J'],L=meta[h]['L'],metric=metric,**d))
        for group,sel in groups.items():
            if group!='all'and metric in ('early','s1'):continue
            F=[(meta[h]['family'],meta[h]['J'],meta[h]['L'],meta[h]['z'])for h in sel]
            mat=np.array([[[V[h,s,m,metric]for s in seeds]for m in ms]for h in sel])
            X=mat.mean(axis=2);n=np.array([meta[h]['n']for h in sel])
            z=ms.index(primary);delta=(mat[:,z:z+1,:]-mat).mean(axis=2);pp=100*delta/n[:,None]
            lo,hi=ci(delta,F,20000 if group=='all'else 3500)
            l2,h2=ci(pp,F,20000 if group=='all'else 3500)
            for j,m in enumerate(ms):
                diff=delta[:,j];c=[counters[h,s,m]for h in sel for s in seeds]
                totals.append(dict(group=group,metric=metric,H=len(sel),method=m,weight=X[:,j].mean(),pp=np.mean(100*X[:,j]/n),
                    paid_mean=mean(v['paid']for v in c),paid_median=median(v['paid']for v in c),accepted=mean(v['accepted']for v in c),
                    checks=mean(v['checks']for v in c),quick=mean(v['quick']for v in c),past_wall=sum(v['paid']>cap for v in c)))
                rec=dict(group=group,metric=metric,primary=primary,other=m,H=len(sel),primary_weight=X[:,z].mean(),other_weight=X[:,j].mean(),
                         delta=diff.mean(),lo=lo[j],hi=hi[j],delta_pp=pp[:,j].mean(),pp_lo=l2[j],pp_hi=h2[j],wins=int(sum(diff<0)),ties=int(sum(diff==0)),losses=int(sum(diff>0)))
                if group=='all'and metric in('fixed','wall'):
                    if m=='e-rich':rec['p_sign']=sign(diff)
                    print(metric,m,*(round(rec[q],4)for q in ('primary_weight','other_weight','delta','lo','hi')),rec['wins'],rec['ties'],rec['losses'],flush=True)
                effects.append(rec)
    write('energetic-totals',totals);write('energetic-runs',details);write('energetic-effects',effects);write('energetic-matrix',units)
if __name__=='__main__':analyze()
