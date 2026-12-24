from guardplan import arms,leaks
from panostats import load,ci,write,weight,sign
from neightune import check_counter
from guardaudit import exact
from statistics import mean
import numpy as np
label="guardhold"
def groups(fam):
    if fam.startswith("out"):return 'near' if int(fam[3:])>4 else 'exact'
    return 'rest'
def check(H,r):
    m=r['method'];x=list(map(int,m[2:m.index('-w-')].split('-')))
    scheme,radius,steps,changes,width=x
    v=m[m.index('-w-')+1:];a,b,*cfg=map(int,v[2:].split('-'))
    h=r['name'];K=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];assert ctr['chosen']==m
    check_counter(H,{**r,'method':'a-'+'-'.join(map(str,cfg[1:]))})
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    q=H[h]['params'];fam=H[h]['family']
    cts=list(map(int,fetch('label')));assert (a,b)==tuple(cts[:2])
    if a:assert (q['original'],q['added'],0)==tuple(cts[2:5])
    z=H[h]['n']+1
    lvl=pre=z;internal=elapsed=done=tests=selected=bases=rank=visits=swaps=0
    if 1<=scheme<=3:
        t=fetch("exact");size,piv,kernel,rank,done,w,*counts=map(int,t[:-1]);internal=float(t[-1])
        assert done and kernel+rank==K and piv+kernel==size
        assert size==(2*q['added']if scheme!=3 else 0)
        if scheme==1 and radius==4:
            zone,dim,best,total=exact(h)
            assert dimension_check(dim,best,total,kernel,w,counts),(h,w,counts,best,total)
        visits=sum(counts)
        r2=fetch("end");elapsed=float(r2[-1])
        bases,swaps,tests,cand,selected,raw,wt,pre=map(int,r2[:-1])
        assert bases<=steps and tests==bases*rank*(rank+1)//2
        assert pre==min(z,raw) and raw<=w and internal<=elapsed and swaps<=max(0,bases-1)*changes
        if kernel<=3:assert selected==(cand<<kernel)
        if scheme==1:
            for e in T:
                if e[:2]!=['F','lift']:continue
                _,_,time,w,leak,*_=e
                word=next(ids for t,rw,ids in r['events']if float(time)==t and int(w)==rw)
                Z=exact(h)[0]
                assert sum(1-(Z>>(j-1)&1)for j in word)==int(leak)
    elif scheme==4:
        lim,bases,tests,pre,elapsed=fetch('timed')
        assert float(lim)==steps*.001
        bases,tests,pre,elapsed=int(bases),int(tests),int(pre),float(elapsed)
    improvements=[u for u in T if u[0]=='U'or u[:2]in (['F','prefix'],['F','lift'])]
    assert len(improvements)==len(r['events'])
    for row,(t,w,ids)in zip(improvements,r['events']):
        i=1 if row[0]=='U'else 2
        assert (float(row[i]),int(row[i+1]))==(t,w)
        if row[0]=='U'and int(row[4])==0:lvl=min(lvl,w)
    prelim=min(lvl,pre)
    wall=weight(r,1.5)
    assert wall<=prelim<=n
    return dict(name=h,n=n,k=K,family=fam,stage=groups(fam),seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],
                target=q['inserted'],projected=q['projected'],s05=weight(r,.05),s10=weight(r,.10),s50=weight(r,.5),
                exact_done=done,internal_s=internal,front_s=elapsed,front_bases=bases,front_tests=tests,front_rank=rank,front_swaps=swaps,
                lifts=visits,full=selected,initial=lvl,before=pre,prelim=prelim,wall=wall,bases=ctr['bases'],elapsed=r['wall'])
def dimension_check(dim,best,total,kernel,w,counts):
    return dim==kernel and best==w and tuple(counts)==total
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*810 and len(H)==270 and len(S)==3 and set(M)==set(A.values())
    assert len({v['family']for v in H.values()})==15 and p['seconds']==1.5
    R=[check(H,r)for r in rows];T={(r['name'],r['seed'],r['method']):r for r in R}
    same=total=good=0
    for h in H:
        for t in S:
            X=lambda key:T[h,t,A[key]]
            f=X('walk');y=X('random')
            for v in A:
                pre=min(X(v)['before'],X('fit')['initial'])
                assert X(v)['prelim']==pre
            if f['stage']=='exact':
                assert X('deterministic')['before']<=f['target'] and f['before']<=f['target']
                good+=1
            if f['stage']=='near':
                total+=1;same+=int(f['front_tests']==y['front_tests'] and f['front_bases']==2048==y['front_bases'])
    print('near matched projection work',same,total,'exact successes',good,flush=True)
    write(label+'-runs',R)
    return H,S,T
def analyze(H,S,T):
    A=arms();names=sorted(H);fam=np.array([H[h]['family']for h in names]);strat=np.array([groups(v)for v in fam])
    n=np.array([H[h]['n']for h in names]);w=np.array([H[h]['params']['inserted']or -1 for h in names])
    controls=['fit','unique','switch50','switch200','random','unpunctured','tiny','deep','deterministic','plain-walk','direct','plain','fixed']
    summary=[];primary=[];unit=[];totals=[];budget=[]
    for group in ('all','near','exact','rest',*dict.fromkeys(fam)):
        sel=np.ones(len(names),bool)if group=='all'else ((strat==group)if group in ('near','exact','rest')else (fam==group))
        for tag,m in A.items():
            a=[T[h,s,m]for h,z in zip(names,sel)if z for s in S]
            r=dict(group=group,method=tag,H=len(a)//3)
            for k in ('front_s','internal_s','front_bases','front_rank','front_swaps','front_tests','full','lifts','bases','elapsed'):
                r[k]=mean(u[k]for u in a)
            r['max_front_s']=max(u['front_s']for u in a);budget.append(r)
    for metric in ('wall','prelim','s10','s50','s05'):
        M={tag:np.array([[T[h,s,m][metric]for s in S]for h in names])for tag,m in A.items()}
        for i,h in enumerate(names):
            unit.append(dict(metric=metric,name=h,family=fam[i],stage=strat[i],n=n[i],k=H[h]['k'],target=w[i],
                             **{a:q[i].mean()for a,q in M.items()}))
        W=np.stack([(M['walk']-M[b]).mean(axis=1)for b in controls],axis=1)
        for group in ('all','near','exact','rest',*dict.fromkeys(fam)):
            sel=np.ones(len(names),bool)if group=='all'else ((strat==group)if group in ('near','exact','rest')else(fam==group))
            for a,x in M.items():
                mask=sel&(w>0);hit=x[mask]<=w[mask,None]
                totals.append(dict(group=group,metric=metric,tag=a,H=int(sel.sum()),weight=x[sel].mean(),pp=(100*x[sel]/n[sel,None]).mean(),
                      targets=int(mask.sum()),reached=int(hit.sum()),all3=int(hit.all(axis=1).sum()),any3=int(hit.any(axis=1).sum())))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if group in ('near','all') else 4000)
            for i,b in enumerate(controls):
                x=d[:,i];j=i+len(controls)
                rec=dict(group=group,H=len(x),metric=metric,first='walk',other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=M['walk'][sel].mean(),other_w=M[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if (group=='near' and ((metric=='wall'and i<4)or(metric=='prelim'and i==4)))or(group=='all'and i==0 and metric=='wall'):
                    rec['p_sign']=sign(x);primary.append(rec)
                summary.append(rec)
    assert len(primary)==6
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(6-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirm',q['group'],q['metric'],q['other'],*[round(q[k],6)for k in ('delta_pp','lo','hi','mean_w','other_w','diff','wins','ties','losses','p_holm')])
    for q in totals:
        if q['group']=='near'and q['metric']=='wall':
            print('near',q['tag'],round(q['weight'],4),q['reached'],q['any3'],q['all3'])
    for q in budget:
        if q['group']=='near'and q['method']in ('walk','random','deep'):
            print('budget',q['method'],*[round(q[k],5)for k in ('front_s','max_front_s','front_bases','front_rank','front_tests','full')])
    write(label+'-primary',primary);write(label+'-matrix',unit);write(label+'-contrasts',summary);write(label+'-totals',totals);write(label+'-budget',budget)
if __name__=='__main__':analyze(*audit())
