"""Matrix-level statistics over paired seeds. All intervals are marginal."""
import numpy as np
from panostats import ci,sign,write
def analyze(label,H,seeds,T,A,contrasts,others,metrics,primary_groups=('all',),
            strata=None,groups=None,resources=('speed','calls','bases_s'),eligible=None,requests=None):
    names=sorted(H);N=len(names)
    families=np.array([H[h]['family']for h in names])
    F=families if strata is None else np.array([strata(H[h])for h in names])
    n=np.array([H[h]['n']for h in names])
    use={'all':np.ones(N,dtype=bool)}
    if groups is not None:use.update({k:np.array([bool(f(H[h]))for h in names])for k,f in groups.items()})
    else:use.update({g:families==g for g in sorted(set(families))})
    assert all(v.shape==(N,)and v.any()for v in use.values())
    e=list(dict.fromkeys([(a,b)for d,a,b in contrasts]+others))
    assert len(contrasts)==len(set(contrasts))
    totals=[];unit=[];summary=[];primary=[];speeds=[]
    for metric in (*metrics,*resources):
        M={tag:np.array([[T[h,s,m][metric]for s in seeds]for h in names]) for tag,m in A.items()
            if eligible is None or eligible(tag,metric)}
        assert all(v.shape==(N,len(seeds))for v in M.values())
        pairs=[(a,b)for a,b in e if a in M and b in M]
        if metric in resources:
            pairs=[(a,b)for a,b in pairs if np.min(M[a])>0 and np.min(M[b])>0]
            if not pairs:continue
            logratios=np.array([(np.log(M[a]/M[b])).mean(axis=1)for a,b in pairs]).T
            lo,hi=np.exp(ci(logratios,F,20000))
            for j,(a,b)in enumerate(pairs):
                speeds.append(dict(metric=metric,first=a,other=b,gm=np.exp(logratios[:,j].mean()),lo=lo[j],hi=hi[j],
                                      a_median=np.median(M[a]),b_median=np.median(M[b])))
            continue
        v={k:t.mean(axis=1)for k,t in M.items()}
        for i,h in enumerate(names):
            unit.append(dict(metric=metric,name=h,family=families[i],stratum=F[i],n=n[i],k=H[h]['k'],**{a:q[i]for a,q in v.items()}))
        W=np.stack([(M[a]-M[b]).mean(axis=1)for a,b in pairs],axis=1)
        for g,sel in use.items():
            B=20000 if g in primary_groups or g=='all' else 4000
            for key,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=g,tag=key,method=A[key],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best=M[key][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),F[sel],B)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=g,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if ((g,metric,a,b)in requests if requests is not None else (g in primary_groups and (metric,a,b) in contrasts)):
                    rec['p_sign']=sign(x);primary.append(rec)
                if g=='all' and (i<6 or metric=='wall'):
                    print(g,metric,a,b,*(round(rec[k],5)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
                summary.append(rec)
    assert len(primary)==(len(requests) if requests is not None else len(contrasts)*len(primary_groups))
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(len(primary)-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirm',q['group'],q['metric'],q['first'],q['other'],*[round(q[k],6)for k in ('delta_pp','lo','hi','mean_w','other_w','diff','wins','ties','losses','p_holm')])
    write(label+'-primary',primary);write(label+'-matrix',unit);write(label+'-contrasts',summary);write(label+'-totals',totals)
    if speeds:write(label+'-throughput',speeds)
    return primary

