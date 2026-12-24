from localholdplan import arms,winners
from localstats import data,load,ci,write
from bundletune import proof
from panostats import sign
from localcases import groups as families
import numpy as np
from statistics import mean
label='localhold'
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*702 and len(H)==234 and len(S)==3 and set(M)==set(A.values())
    assert set(v['family']for v in H.values())==set(families)and p['seconds']==3
    table={};traces={};records=[];extras=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        if m.startswith('w-'):
            q,traces[h,s,m]=proof(p,H,v,True)
            extras.append(q)
        else:
            q,traces[h,s,m]=data(H,v,p)
            records.append(q)
        table[h,s,m]=q
    scalar=paired=full=0
    for m in M:
        if m[0]!='z':continue
        for h in H:
            for t in S:
                end1,r=traces[h,t,m];end2,w=traces[h,t,'t'+m[1:]]
                cap=min(end1,end2)
                assert [z for z in r if z[0]<=cap]==[z for z in w if z[0]<=cap]
                scalar+=1
    for h in H:
        for t in S:
            X=lambda key:table[h,t,A[key]]
            f=X('partial')
            for tag in ('random','mixed'):
                v=X(tag)
                for k in ('fixed','kept','local','rank','M','Q','B','k_eff','r_eff','independent','passes','found'):
                    assert f[k]==v[k],(h,t,tag,k,f[k],v[k])
            for k in ('fixed','closure','live','mobile'):
                assert f[k]==X('mixed')[k]==X('all')[k]
            for k in ('M','Q','B','k_eff','r_eff'):assert X('all')[k]==X('plain-D')[k]
            paired+=1
            if f['family']=='full' and not f['active']:
                for m in ('partial','short','all','random','mixed','limited'):
                    for k in ('probes','bases','checks'):assert X(m)[k]==X('plain-D')[k]
                full+=1
    print('scalar paths',scalar,'matched lock and table counts',paired,'full without local',full,flush=True)
    write(label+'-runs',records);write(label+'-pairs',extras)
    return H,S,table
def analyze(H,S,T):
    A=arms();print('winners',winners())
    names=sorted(H);fam=np.array([H[h]['family']for h in names]);groups=['all','beyond-pairs',*families]
    n=np.array([H[h]['n']for h in names])
    P=[('partial','random'),('partial','mixed'),('all','plain-D'),('partial','vanilla'),('partial','short-best'),
       ('partial','full-best'),('partial','pairs')]
    pairs=P+[('partial','short'),('partial','all'),('partial','plain-D'),('partial','quarter'),('partial','three'),
        ('partial','limited'),('partial','half-cap'),('all','all-random'),('all','all-mixed'),('short-best','vanilla'),
        ('short','plain-D'),('quarter-best','partial'),('full-best','vanilla'),('half-B','plain-B'),('half-V','plain-V'),
        ('half-G','plain-G'),('scalar-partial','scalar-vanilla'),('scalar-partial','scalar-random'),
        ('scalar-partial','scalar-short-best'),('scalar-partial','scalar-all'),('scalar-all','scalar-plain-D')]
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
            sel=np.ones(len(names),bool)if g=='all'else ~np.isin(fam,['pairs','full'])if g=='beyond-pairs'else fam==g
            for key,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=g,tag=key,method=A[key],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best3=M[key][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if g=='all'else 4000)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=g,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if g=='all' and ((metric=='probes'and i in(0,1,2))or(metric=='wall'and i in(3,4,5,6))):
                    rec['p_sign']=sign(x);primary.append(rec)
                if (g=='all' and(i<7 or metric=='wall'))or(g in ('beyond-pairs','pinned') and i==3):
                    print(g,metric,a,b,*(round(rec[k],5)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
                summary.append(rec)
    assert len(primary)==7
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(7-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirm',q['metric'],q['first'],q['other'],*[round(q[k],6)for k in ('delta_pp','lo','hi','mean_w','other_w','diff','wins','ties','losses','p_holm')])
    write(label+'-primary',primary);write(label+'-matrix',unit);write(label+'-contrasts',summary);write(label+'-totals',totals);write(label+'-throughput',resources)
if __name__=='__main__':analyze(*audit())
