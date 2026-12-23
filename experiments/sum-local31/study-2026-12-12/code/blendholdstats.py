"""Independent counter audit. Distinguish same queries, same full checks and time."""
from blendholdplan import arms, DENSE
from blendtune import grades
from neightune import settings
from panostats import load,ci,sign,write,weight
from math import comb
from collections import defaultdict
import numpy as np
LABEL='blendhold'
fixed=400000000
def measurements(p,H,v):
    h,s,m=v['name'],v['seed'],v['method']
    a2,a3,a4,final=grades(H,v)
    pad,addr,lg,kg,tau,fifo,keep,ratio,split,steps=settings(m)
    k=H[h]['k'];t=p['seconds'];L=min(256,k*split//100);K=comb(k-L,2)
    stats=v['counts'];events=v['events'];x=stats['record']
    first=next(z for z in x if z[:2]==['F','goals'])
    b,q,w=map(int,first[2:5]);assert float(first[5])==t==4
    chunk=64*comb(k-k//2,2);G=1<<lg
    assert q==fixed and w==200000+k*(k+1)//2 and b==4*((fixed+chunk-1)//chunk)
    assert stats['bases']>=b and stats['checks']>=w and stats['quick']>=q
    history=[];updates=[z for z in x if z[0]=='U'];assert len(updates)==len(events)
    nav=iter(z for z in x if z[:2]==['F','nav'])
    for z,(u,y,ids)in zip(updates,events):
        _,time,wt,d,base,c,*_=z;bb=int(base);cc=int(c)
        assert float(time)==u and int(wt)==y and cc<=stats['checks'] and bb<=stats['bases']
        if not bb:
            assert cc<=w-200000;progress=0
        else:
            assert cc>w-200000
            raw=next(nav);B,C,i,j,progress=map(int,raw[2:])
            assert (B,C)==(bb,cc) and L<=j<i<k
            assert progress==G*((bb-1)*K+comb(i-L,2)+j-L+1)
        assert not history or (history[-1][1]<cc and history[-1][2]<=progress)
        history.append((bb,cc,progress,y,ids))
    assert next(nav,None)==None
    outer=v['wall'];goals=dict(b_goal=b,q_goal=q,w_goal=w)
    U=sum(float(z[1])<=t for z in updates)-1
    assert U>=0 and int(updates[U][2])==weight(v,t)
    last=int(updates[U][3])if int(updates[U][4])else 0
    assert last in (0,2,3,4)
    r=dict(name=h,family=H[h]['family'],n=H[h]['n'],k=k,seed=s,method=m,job=v['job'],cpu=v['cpu'],
           wall=weight(v,t),s1=weight(v,1),s01=weight(v,.1),bases=min(y for i,j,z,y,_ in history if i<=b),
           probes=min(y for i,j,z,y,_ in history if z<=q),checks=min(y for i,j,z,y,_ in history if j<=w),
           quick_s=stats['quick']/outer,checks_s=stats['checks']/outer,bases_s=stats['bases']/outer,elapsed=outer,
           g2=a2,g3=a3,g4=a4,order=last,postorder=final,**goals)
    return r,(stats['bases'],history)
def audit():
    p,H,ms,seeds,rows=load(LABEL);A=arms()
    assert len(rows)==len(set(A.values()))*900 and len(H)==300 and len(seeds)==3 and set(ms)==set(A.values())
    assert set(v['family']for v in H.values())==set(DENSE)
    index={};rec=[];traces={}
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        r,traces[h,s,m]=measurements(p,H,v)
        index[h,s,m]=r;rec.append(r)
    count=0
    for m in ms:
        if m[0]!='z':continue
        for h in H:
            for s in seeds:
                u,hu=traces[h,s,m];v,hv=traces[h,s,'b'+m[1:]]
                cap=min(u,v)
                assert [z for z in hu if z[0]<=cap]==[z for z in hv if z[0]<=cap]
                count+=1
    print('identical scalar/native histories',count,'max elapsed',max(z['elapsed']for z in rec),'over4.1',sum(z['elapsed']>4.1 for z in rec),flush=True)
    write(LABEL+'-runs',rec)
    sel=[]
    for tag,m in A.items():
        subset=[v for v in rec if v['method']==m]
        w={f'share{j}':np.mean([r[f'g{j}']/(r['g2']+r['g3']+r['g4'])for r in subset])for j in (2,3,4)}
        g={f'final{j}':sum(r['order']==j for r in subset)for j in (0,2,3,4)}
        sel.append(dict(tag=tag,method=m,**w,**g))
    write(LABEL+'-grades',sel)
    return H,seeds,index
pairs=[('B3','B-pad0'),('D3','D-pad0'),('B3','C-pad3'),('B3','B0'),('B3','D3'),('B3','D0'),
       ('B0','D0'),('D3','D0'),('B3','old-B0'),('B3','old-D0'),
       ('B-pad0','C-pad0'),('B-fresh3','B-fresh0'),('D-fresh3','D-fresh0'),('B-fresh3','C-fresh3'),
       ('B-fresh0','C-fresh0'),('B3','B-fresh3'),('D3','D-fresh3'),('B-pad0','B-fresh0'),
       ('B-pad1','B-pad0'),('B-pad2','B-pad0'),('D-pad1','D-pad0'),('D-pad2','D-pad0'),
       ('B-alt3','B0'),('D-alt3','D0'),('old-B3','old-B0'),('old-D3','old-D0'),
       ('old-B3','old-C3'),('old-B0','old-C0'),('old-B0','old-D0'),('B3','old-B3'),
       ('old-B3','old-D3'),('old-B3','old-D0')]
pairs+= [('scalar-'+a,'scalar-'+b) for a,b in pairs[:8]]
pairs+= [(a,'scalar-'+a)for a in ('B3','D3','B0','D0','C-pad3')]
assert len(set(pairs))==len(pairs)
def analyze(H,seeds,index):
    A=arms();names=sorted(H);fam=np.array([H[h]['family']for h in names]);groups=['all',*DENSE]
    n=np.array([H[h]['n']for h in names])
    totals=[];unit=[];summary=[];primary=[];resources=[]
    for metric in ('wall','probes','bases','checks','s1','s01','quick_s','checks_s','bases_s'):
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
            if g!='all'and metric in ('s1','s01'):continue
            for key,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=g,tag=key,method=A[key],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best3=M[key][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if g=='all'else 4000)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=g,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if g=='all' and ((metric=='probes'and i<3)or(metric=='wall'and 3<=i<6)):
                    rec['p_sign']=sign(x);primary.append(rec)
                if g=='all' and(i<6 or metric=='wall'):
                    print(metric,a,b,*(round(rec[k],5)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
                summary.append(rec)
    assert len(primary)==6
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(6-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirmatory',q,flush=True)
    write(LABEL+'-matrix',unit);write(LABEL+'-contrasts',summary);write(LABEL+'-totals',totals);write(LABEL+'-throughput',resources)
if __name__=='__main__':analyze(*audit())
