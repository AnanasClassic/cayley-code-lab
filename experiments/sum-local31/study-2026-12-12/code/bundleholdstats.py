from bundleholdplan import arms,winners
from bundletune import load,proof,ci,write
from panostats import sign
from bundlecases import families
import numpy as np
from statistics import mean
label='bundlehold'
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*576 and len(H)==192 and len(S)==3 and set(M)==set(A.values())
    assert set(v['family']for v in H.values())==set(families)and p['seconds']==3
    table={};traces={};records=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        q,traces[h,s,m]=proof(p,H,v,True)
        table[h,s,m]=q;records.append(q)
    scalar=paired=0
    for m in M:
        if m[0]!='z':continue
        for h in H:
            for t in S:
                end1,r=traces[h,t,m];end2,w=traces[h,t,'w'+m[1:]]
                cap=min(end1,end2)
                assert [z for z in r if z[0]<=cap]==[z for z in w if z[0]<=cap]
                scalar+=1
    for h in H:
        for t in S:
            f=table[h,t,A["fit"]];other=table[h,t,A['random']]
            paired+=int(f['nfix']==other['nfix'])
            assert f['nfix']==table[h,t,A['mixed']]['nfix']
            if f['family']=='distinct':
                for u,v in [('fit','unique'),('old','unique')]:
                    x=table[h,t,A[u]];y=table[h,t,A[v]]
                    assert x['heavy']==y['heavy']==x['zeros']==y['zeros']==0
                    assert (x['probes'],x['bases'],x['checks'])==(y['probes'],y['bases'],y['checks'])
    print('scalar paths',scalar,'same # fixed',paired,flush=True)
    write(label+'-runs',records)
    return H,S,table
def analyze(H,S,T):
    A=arms();print('winners',winners())
    names=sorted(H);fam=np.array([H[h]['family']for h in names]);groups=['all','repeated-no-pinned',*families]
    n=np.array([H[h]['n']for h in names])
    P=[('fit','unique'),('fit','random'),('fit','mixed'),('fit','global'),('fit','simple'),('walk','flat')]
    pairs=P+[('fit','old'),('max','half'),('fit','walk'),('simple','prior'),('unique','raw'),('held','fit'),('clean','global'),('max','unique'),('max','maxRaw'),
            ('scalar-fit','scalar-unique'),('scalar-fit','scalar-old'),('scalar-fit','scalar-mixed'),('scalar-fit','scalar-global'),('scalar-max','scalar-unique')]
    totals=[];unit=[];summary=[];primary=[];resources=[]
    for metric in ('wall','probes','bases','checks','s1','speed','calls','bases_s'):
        M={tag:np.array([[T[h,s,m][metric]for s in S]for h in names])for tag,m in A.items()}
        if metric in ('speed','calls','bases_s'):
            logratios=np.array([(np.log(M[a]/M[b])).mean(axis=1)for a,b in pairs]).T
            lo,hi=np.exp(ci(logratios,fam,20000))
            for j,(a,b)in enumerate(pairs):
                resources.append(dict(metric=metric,first=a,other=b,gm=np.exp(logratios[:,j].mean()),lo=lo[j],hi=hi[j],
                                      a_median=np.median(M[a]),b_median=np.median(M[b])))
            continue
        v={k:t.mean(axis=1)for k,t in M.items()}
        for i,h in enumerate(names):
            unit.append(dict(metric=metric,name=h,family=fam[i],n=n[i],k=H[h]['k'],**{a:q[i]for a,q in v.items()}))
        W=np.stack([(M[a]-M[b]).mean(axis=1)for a,b in pairs],axis=1)
        for g in groups:
            sel=np.ones(len(names),bool)if g=='all'else ~np.isin(fam,['pinned','distinct'])if g=='repeated-no-pinned'else fam==g
            for key,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=g,tag=key,method=A[key],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best3=M[key][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if g=='all'else 4000)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=g,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if g=='all' and ((metric=='probes'and i in(0,1,2,5))or(metric=='wall'and i in(3,4))):
                    rec['p_sign']=sign(x);primary.append(rec)
                if (g=='all' and(i<7 or metric=='wall'))or(g in ('repeated-no-pinned','pinned') and i==3):
                    print(g,metric,a,b,*(round(rec[k],5)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
                summary.append(rec)
    assert len(primary)==6
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(6-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirm',q['metric'],q['first'],q['other'],*[round(q[k],6)for k in ('delta_pp','lo','hi','mean_w','other_w','diff','wins','ties','losses','p_holm')])
    write(label+'-primary',primary);write(label+'-matrix',unit);write(label+'-contrasts',summary);write(label+'-totals',totals);write(label+'-throughput',resources)
if __name__=='__main__':analyze(*audit())
