from foldholdplan import arms
from foldcases import SHAPES,GROUPS
from foldstats import extract,traits,IMP
from panostats import load,ci,write,sign,weight
import numpy as np
from statistics import mean
from math import comb
from collections import Counter
import json
L='foldhold'
def audit():
    p,H,M,S,rows=load(L);A=arms()
    assert p['rounds']==1024 and p['seconds']==4 and len(H)==300 and len(S)==3 and len(rows)==24300 and set(A.values())==set(M)
    assert Counter((v['family'],v['J'],v['L'],v['z'])for v in H.values())=={(g,*t):3 for t in SHAPES for g in GROUPS}
    prior={x['rref_sha256']for f in ('polhold','levelwork','energetic')for x in json.load(open(f+'.json'))}
    assert all(v['rref_sha256']not in prior for v in H.values())
    chains={};init={};R={};history={};groups={};rec=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        q,x=extract(p,H,v)
        v0=v['counts'];T=v0['record']
        k=H[h]['k'];S0=comb(k+1,2)
        q['s01']=weight(v,.1)
        if m!=IMP:
            b,z=x
            mode,g,G,o,pad,tau,u,f,count,cycle,scale=traits(m)
            fixed=(q['proposals'],q['legal'],q['passed'])
            key=(h,s,g,count,cycle,scale)
            assert chains.setdefault(key,fixed)==fixed
            start=[v[1:]for v in z if v[0]==0]
            assert start and init.setdefault((h,s),start)==start
            def take(label):return list(map(int,next(t[2:]for t in T if t[:2]==['F',label])))
            top,falls,floor,signature=take('top')
            assert top==(mode=='top')and 0<=floor<=q['checks']
            if top:
                assert q['checks']==S0+v0['queries']
                fixedfall,sig=take('fallback')
                q.update(fallback=fixedfall,index_hash=sig)
                assert groups.setdefault((h,s),sig)==sig and fixedfall<=falls
                assert q['full']==S0+1024*comb(k-min(256,k//2),2)
                assert q['compare']==8*(q['full']-S0)
            else:assert not falls
            if G==8 and tau==18 and mode=='hit':
                assert floor==1000000+S0
                q['million']=min(w for b0,c,w,idx in z if c<=floor)
            else:assert not floor
            q['extra']=q['full']-S0
            history[h,s,m]=x
        rec.append(q);R[h,s,m]=q
    repeats=0
    for h in H:
        for s in S:
            f=lambda c:R[h,s,A[c]]
            for a,b in (('active','aligned'),('top','unranked'),('active','top'),('active','unpad')):
                u,v=f(a),f(b)
                assert [u[g]for g in ('proposals','passed','legal','compare')]==[v[g]for g in ('proposals','passed','legal','compare')]
                if a=='top':assert u['extra']==v['extra']and u['index_hash']==v['index_hash']
            for a in ('active','aligned'):
                i,u=history[h,s,A[a]];j,v=history[h,s,A['scalar-'+a]]
                b=min(i,j)
                assert [r for r in u if r[0]<=b]==[r for r in v if r[0]<=b]
                repeats+=1
    assert len(groups)==len(init)==900 and repeats==1800
    print('initializations',len(init),'matched chains',len(chains),'full-check controls',len(groups),'scalar replay',repeats,'max return',max(v['elapsed']for v in rec))
    write(L+'-runs',rec)
    return H,S,R
PRIMARY=[('fixed','top','unranked'),('fixed','active','aligned'),('million','active','aligned'),('wall','active','aligned'),('wall','active','log'),('wall','byJ','fixedJ')]
PAIRS=list(dict.fromkeys([(a,b)for f,a,b in PRIMARY]+[('active',b)for b in (
    'ordinary','corr','bestDirect','bestFixed','imp','unpad','top','sample4','sample16','activeCorr','scalar-active','byJ','hybrid')]
    +[('scalar-active','scalar-aligned'),('scalar-active','aligned'),('byJ','log'),('byJ','oldJ'),('byJ','corr'),
      ('byJ','imp'),('hybrid','legacy'),('hybrid','fixedJ'),('top','log'),('unranked','log'),('aligned','log'),('hybrid','imp'),('activeCorr','corr')]))
def analyze(H,S,R):
    A=arms();names=sorted(H)
    def table(h):
        k=H[h]['J'];y=str(k)if k<6 else '67'
        return dict(**A,byJ=A['pick'+y],fixedJ=A['baseline'+y],oldJ=A['old'+y],hybrid=A['imp'if k==3 else 'pick'+y],legacy=A['imp'if k==3 else 'log'])
    grid={h:table(h)for h in names}
    group={'all':names,'J3':[],'J4':[],'J5':[],'J67':[],'J45':[],'J4+':[]}
    for h,v in H.items():
        j=v['J'];group['J'+(str(j)if j<6 else '67')].append(h)
        if j>3:group['J4+'].append(h)
        if j in (4,5):group['J45'].append(h)
        group.setdefault(v['family'],[]).append(h)
    notes=[];contrasts=[];totals=[];primary=[];resources=[]
    for metric in ('fixed','million','wall','early','s01'):
        vals={}
        for tag in grid[names[0]]:
            runs=[[R[h,s,grid[h][tag]]for s in S]for h in names]
            if all(metric in x for row in runs for x in row):
                vals[tag]=np.array([[v[metric]for v in row]for row in runs])
        pairs=[(a,b)for a,b in PAIRS if a in vals and b in vals]
        means={a:q.mean(axis=1)for a,q in vals.items()}
        for i,h in enumerate(names):
            notes.append(dict(name=h,metric=metric,family=H[h]['family'],n=H[h]['n'],k=H[h]['k'],J=H[h]['J'],L=H[h]['L'],**{a:q[i]for a,q in means.items()}))
        W=np.stack([(vals[a]-vals[b]).mean(axis=1)for a,b in pairs],axis=1)
        n=np.array([H[h]['n']for h in names]);z=100*W/n[:,None]
        for g,hs in group.items():
            if g!='all'and metric in ('early','s01'):continue
            k=[names.index(h)for h in hs]
            f=[(H[h]['family'],H[h]['J'],H[h]['L'])for h in hs]
            lo,hi=ci(np.hstack((z[k],W[k])),f,20000 if g=='all'or g.startswith('J')else 4000)
            for tag,v in means.items():
                total=dict(metric=metric,group=g,tag=tag,H=len(k),weight=v[k].mean(),pp=(100*v[k]/n[k]).mean(),best3=vals[tag][k].min(axis=1).mean())
                if metric in ('fixed','wall')and (g.startswith('J')or g=='all'):
                    rr=[R[h,s,grid[h][tag]]for h in hs for s in S]
                    for t in ('compare','extra','fallback','proposals','passed','fixed_time','bases_s','checks_s','accepted','active','thin'):
                        if all(t in x for x in rr):total[t]=mean(x[t]for x in rr)
                totals.append(total)
            for i,(a,b)in enumerate(pairs):
                j=i+len(pairs);v=z[k,i]
                row=dict(group=g,H=len(k),metric=metric,first=a,other=b,delta_pp=v.mean(),lo=lo[i],hi=hi[i],diff=W[k,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                  mean_w=means[a][k].mean(),other_w=means[b][k].mean(),wins=sum(v<0),ties=sum(v==0),losses=sum(v>0))
                if g=='all'and (metric,a,b)in PRIMARY:
                    row['p_sign']=sign(v);primary.append(row)
                contrasts.append(row)
                if (g=='all'or g.startswith('J'))and (metric,a,b)in PRIMARY:
                    print(g,metric,a,b,*(round(row[t],5)for t in ('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
    assert len(primary)==len(PRIMARY)
    mx=0
    for j,u in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,u['p_sign']*(len(primary)-j)));u['p_holm']=mx
        print('primary',u['metric'],u['first'],u['other'],round(u['diff'],6),u['p_sign'],mx,flush=True)
    write(L+'-matrix',notes);write(L+'-contrasts',contrasts);write(L+'-totals',totals);write(L+'-primary',primary)
if __name__=="__main__":analyze(*audit())
