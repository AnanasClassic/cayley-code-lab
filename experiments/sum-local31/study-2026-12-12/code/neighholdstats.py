"""Independent score and work audit. Preserve negative results and all reference arms."""
import numpy as np
from statistics import median
from panostats import load,ci,sign,write,weight
from neightune import check_counter,settings
from neighholdplan import arms,DENSE
from math import comb
LABEL='neighhold'
def audit():
    p,H,ms,seeds,rows=load(LABEL);A=arms()
    assert len(rows)==18900 and len(H)==300 and len(seeds)==3 and set(ms)==set(A.values())
    assert set(v['family']for v in H.values())==set(DENSE)
    index={};rec=[];traces={}
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        mode='a'+m[1:]
        check_counter(H,{**v,'method':mode})
        assert v['counts']['chosen']==mode
        k=H[h]['k'];t=p['seconds'];k2=comb(k-k//2,2)
        stats=v['counts'];events=v['events'];x=stats['record']
        first=next(z for z in x if z[:2]==['F','goals'])
        b,q,w=map(int,first[2:5]);assert float(first[5])==t==4
        chunk=64*k2;G=1<<settings(m)[1]
        assert q==((400000000+chunk-1)//chunk)*chunk and w==200000+k*(k+1)//2 and b*16*k2==q
        assert stats['bases']>=b and stats['checks']>=w and stats['quick']>=q
        history=[];updates=[z for z in x if z[0]=='U'];assert len(updates)==len(events)
        for z,(u,y,ids)in zip(updates,events):
            _,time,wt,d,base,c,*_=z;bb=int(base);cc=int(c)
            assert float(time)==u and int(wt)==y and cc<=stats['checks']and bb<=stats['bases']
            assert not history or history[-1][1]<cc
            history.append((bb,cc,y,ids))
        outer=v['wall'];goals=dict(b_goal=b,q_goal=q,w_goal=w)
        r=dict(name=h,family=H[h]['family'],n=H[h]['n'],k=k,seed=s,method=m,job=v['job'],cpu=v['cpu'],
               wall=weight(v,t),s1=weight(v,1),bases=min(y for i,j,y,_ in history if i<=b),
               probes=min(y for i,j,y,_ in history if i*G*k2<=q),checks=min(y for i,j,y,_ in history if j<=w),
               quick_s=stats['quick']/outer,checks_s=stats['checks']/outer,bases_s=stats['bases']/outer,elapsed=outer,**goals)
        traces[h,s,m]=stats['bases'],history;index[h,s,m]=r;rec.append(r)
    count=0
    for m in ms:
        if m[0]!='z':continue
        for h in H:
            for s in seeds:
                u,hu=traces[h,s,m];v,hv=traces[h,s,'a'+m[1:]]
                cap=min(u,v)
                assert [z for z in hu if z[0]<=cap]==[z for z in hv if z[0]<=cap]
                count+=1
    print('identical scalar/native histories',count,'max elapsed',max(z['elapsed']for z in rec),'over4.1',sum(z['elapsed']>4.1 for z in rec),flush=True)
    write(LABEL+'-runs',rec)
    return H,seeds,index
def analyze(H,seeds,index):
    A=arms();names=sorted(H);fam=np.array([H[h]['family']for h in names]);groups=['all',*DENSE]
    n=np.array([H[h]['n']for h in names])
    pairs=[('B','cube6-18'),('B','D'),('B','L'),('B','previous'),('B','block6-18'),('B','direct'),('B','q18'),
           ('scalar-B','scalar-cube6-18'),('scalar-B','scalar-D'),('scalar-B','scalar-L'),('scalar-B','scalar-block6-18'),
           ('B','scalar-B'),('D','scalar-D'),('L','scalar-L'),('ball5-18','L'),('ball5-20','cube5-20'),
           ('ball6-20','cube6-20'),('ball6-20','block6-20'),('ball5-20','block5-20'),('ball5-18','block5-18')]
    totals=[];unit=[];summary=[];primary=[];resources=[]
    for metric in ('wall','probes','bases','checks','s1','quick_s','checks_s','bases_s'):
        M={tag:np.array([[index[h,s,m][metric]for s in seeds]for h in names])for tag,m in A.items()}
        if metric.endswith('_s'):
            for tag in M:assert M[tag].min()>0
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
            sel=np.ones(len(names),bool)if g=='all'else(fam==g)
            if g!='all'and metric=='s1':continue
            for key,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=g,tag=key,method=A[key],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best3=M[key][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if g=='all'else 4000)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=g,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if g=='all' and metric=='wall'and i<2:rec['p_sign']=sign(x);primary.append(rec)
                if g=='all' and(i<5 or metric=='wall'):
                    print(metric,a,b,*(round(rec[k],5)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
                summary.append(rec)
    small,large=sorted(primary,key=lambda t:t['p_sign'])
    small['p_holm']=min(1.,2*small['p_sign']);large['p_holm']=max(small['p_holm'],large['p_sign'])
    print('confirmatory',[(q['first'],q['other'],q['p_sign'],q['p_holm'])for q in primary])
    write(LABEL+'-matrix',unit);write(LABEL+'-contrasts',summary);write(LABEL+'-totals',totals);write(LABEL+'-throughput',resources)
if __name__=='__main__':analyze(*audit())
