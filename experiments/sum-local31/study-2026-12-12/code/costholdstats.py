from costholdplan import arms,choose
from localstats import data as old
from coststats import data,load,ci,write
from bundletune import proof
from panostats import sign
from costcases import families,extra
import numpy as np
from statistics import mean
label='costhold'
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*864 and len(H)==288 and len(S)==3 and set(M)==set(A.values())
    assert set(v['family']for v in H.values())==set(families)and p['seconds']==2.5
    table={};traces={};records=[];extras=[];older=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        if m.startswith('w-'):
            q,traces[h,s,m]=proof(p,H,v,True)
            extras.append(q)
        elif m.startswith('t-'):
            q,traces[h,s,m]=old(H,v,p)
            older.append(q)
        else:
            q,traces[h,s,m]=data(H,v,p)
            records.append(q)
        table[h,s,m]=q
    scalar=paired=equal=0
    for m in M:
        if m[0]!='z':continue
        for h in H:
            for t in S:
                end1,r=traces[h,t,m];end2,w=traces[h,t,'c'+m[1:]]
                cap=min(end1,end2)
                assert [z for z in r if z[0]<=cap]==[z for z in w if z[0]<=cap],(h,t,m)
                scalar+=1
    for h in H:
        for t in S:
            X=lambda key:table[h,t,A[key]]
            for base in ('joined','loose'):
                f=X(base)
                for tag in ('rows','cheap','shuffle','reverse','wrong'):
                    v=X(base+'-'+tag)
                    for k in ('fixed','local','rank','M','Q','B','independent','passes','found',
                              'closure','mobile','live','left_fixed','right_fixed','left_free','right_free'):
                        assert f[k]==v[k],(h,t,base,tag,k,f[k],v[k])
                    paired+=1
                if f['family']=='full' and not f['fixed']:
                    for tag in ('rows','cheap','alt','zero','full'):
                        v=X(base+'-'+tag)
                        for k in ('probes','bases','checks'):assert v[k]==f[k],(h,t,base,tag,k,v[k],f[k])
                    equal+=1
    print('scalar paths',scalar,'matched lock and table counts',paired,'full without local',equal,flush=True)
    write(label+'-runs',records);write(label+'-pairs',extras);write(label+'-previous',older)
    return H,S,table
def analyze(H,S,T):
    A=arms();print('winners',choose())
    names=sorted(H);fam=np.array([H[h]['family']for h in names]);groups=['all','unseen','old','beyond-pairs',*families]
    n=np.array([H[h]['n']for h in names])
    P=[(g,g+'-'+r)for g in ('joined','loose')for r in ('rows','cheap')]
    P+=[(g,g+'-'+r)for g in ('joined','loose')for r in ('tuned-row','tuned-cheap')]
    P+=[(g,'partial')for g in ('joined','loose')]
    pairs=P+[('joined','loose')]+[(g,g+'-'+t)for g in ('joined','loose')for t in ('alt','shuffle','wrong','zero','full','reverse')]
    pairs+=[(g,t)for g in ('joined','loose')for t in ('vanilla','plain-D','short-best','full-best','quarter-best','pairs')]
    pairs+=[('scalar-'+g,'scalar-'+g+'-'+r)for g in ('joined','loose')for r in ('rows','cheap')]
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
            sel=np.ones(len(names),bool)if g=='all'else np.isin(fam,extra)if g=='unseen'else ~np.isin(fam,extra)if g=='old'else ~np.isin(fam,['pairs','full','three-copy'])if g=='beyond-pairs'else fam==g
            for key,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=g,tag=key,method=A[key],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best3=M[key][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if g=='all'else 4000)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=g,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if g=='all' and ((metric=='probes'and i<4)or(metric=='wall'and 4<=i<10)):
                    rec['p_sign']=sign(x);primary.append(rec)
                if (g=='all' and(i<10 or metric=='wall'))or(g in ('unseen','beyond-pairs','pinned') and i in (0,1,2,3,8,9)):
                    print(g,metric,a,b,*(round(rec[k],5)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
                summary.append(rec)
    assert len(primary)==10
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(10-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirm',q['metric'],q['first'],q['other'],*[round(q[k],6)for k in ('delta_pp','lo','hi','mean_w','other_w','diff','wins','ties','losses','p_holm')])
    write(label+'-primary',primary);write(label+'-matrix',unit);write(label+'-contrasts',summary);write(label+'-totals',totals);write(label+'-throughput',resources)
if __name__=='__main__':analyze(*audit())
