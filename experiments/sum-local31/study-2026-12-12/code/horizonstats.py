"""Common trajectory inference. Weight differences are first averaged by matrix."""
from pathlib import Path
import numpy as np
from statistics import mean
import collections,json,math,gzip,csv,sys
from divstats import load,weight,ci,sign,write,verify,META,optimum,canonical,digest
STEPS=[.25,1,2,4,8,15,20,30,45,60,90,120]
LONG_STEPS=[15,30,60,120,180,300,450,600,900,1200,1500,1800,2400,3000,3600]
TRIM={'direct-sum','mixed-rows','repeated','triples','varied','nested','grid'}
LONG={'halfhour':1800,'pointclock':3600,'matlong':600}
def plan(label):
    if label=='matlong':
        from matlongplan import arms
        return arms(),[('local',m)for m in ('part','prior','physical','whole','support')]+[('support',m)for m in ('part','physical','whole')],120
    if label=='halfhour':
        from halfhourplan import arms
        return arms(),[('part',m)for m in ('regular','prior')],120
    if label=='pointclock':
        from pointclockplan import arms
        return arms(),[('late',m)for m in ('same','greedy','match-limit')],120
    if label=='pointlong':
        from pointlongplan import arms
        a=arms()
        return a,[('late',x)for x in a if x!='late']+[('greedy','same')],2.4
    if label in ('starlong','starclean'):
        from starlongplan import arms
        return arms(),[('star',x)for x in ('off','zero','full')],3
    if label=='tablelong':
        from tablelongplan import arms
        return arms(),[('paid',x)for x in ('native','direct','low')],4
    if label=='veillong':
        from veillongplan import arms
        return arms(),[('guide','omit'),('hidden','neutral')],2.4
    if label=='divlong':
        from divlongplan import longarms
        return longarms(),[('part',m)for m in ('whole','regular','samewhole','prior','degree','rwAuto')],4
    raise KeyError(label)
def adj(C):
    mx=0.
    for j,z in enumerate(sorted(C,key=lambda r:r['p_sign'])):
        mx=max(mx,min(1.,(len(C)-j)*z['p_sign']));z['p_holm']=mx
def group(label,r):
    if label in ('starlong','starclean'):return f"{r['family']}-{r['J']}-{r['L']}-{r['z']}"
    return r['family']+('/'+str(r['params']['pct'])if label=='veillong'else '')
def bands(D,g,reps=20000):
    # All times in one pair. Adjacent columns use the same bootstrap draw.
    rng=np.random.default_rng(128887723);T=np.zeros((reps,D.shape[1]))
    for f in sorted(set(g)):
        ids=[j for j,x in enumerate(g)if x==f];L=len(ids)
        T+=rng.multinomial(L,[1/L]*L,size=reps)@D[ids]
    T/=len(g);sd=T.std(axis=0);m=D.mean(axis=0)
    k=np.percentile(np.max(np.abs(T-m)/np.maximum(sd,1e-14),axis=1),95)
    return m-k*sd,m+k*sd
def partial(label):
    base=Path('results',label);p=json.load(open(base/'plan.json'))
    allcases=json.load(open(label+'.json'));a={r['id']:r for r in allcases};META.update(a)
    F={r['family']for r in allcases};n=len(F)*3
    k=0
    while k<len(p['groups'])and(base/f'{k:05}.json.gz').exists():k+=1
    k=k-k%n
    if k==0:raise ValueError((label,'no full strata yet'))
    rows=[];H={};seeds=set();M=sorted(p['groups'][0][2]);slots={};hashes=collections.defaultdict(set)
    for j,(name,s,O) in enumerate(p['groups'][:k]):
        if name not in H:
            item=H[name]=a[name];raw=Path('inputs',name+'.txt').read_bytes()
            assert digest(raw)==item['sha256']and canonical(raw)==(item['n'],item['r'],item['rref_sha256'])
        v=json.loads(gzip.decompress((base/f'{j:05}.json.gz').read_bytes()))
        assert v['name']==name and v['seed']==s and [r['method']for r in v['rows']]==O and M==sorted(O)
        assert len(v['cpu'])==1 and slots.setdefault((v['slurm'],v['rank']),(v['host'],v['cpu'][0]))==(v['host'],v['cpu'][0])
        for file,z in v['binaries'].items():hashes[file].add(z)
        seeds.add(s)
        for r in v['rows']:
            verify(name,r['events'])
            assert r['wall']>=.97*p['seconds']or optimum(name,r['events'][-1][1])
            r.update(name=name,seed=s,job=v['slurm'],cpu=v['cpu'][0]);rows.append(r)
    for job in {f[0]for f in slots}:
        used=[c for key,c in slots.items()if key[0]==job]
        assert len(used)==len(set(used))
    assert all(len(u)==1 for u in hashes.values())
    assert len(seeds)==3 and len(H)*3==k and len({*collections.Counter(v['family']for v in H.values()).values()})==1
    print('interim',label,len(H),k,len(rows),sum(len(r['events'])for r in rows),'witnesses')
    return p,H,M,sorted(seeds),rows
def unit(label,interim=False):
    a,pairs,anchor=plan(label)
    if label in ('tablelong','divlong'):
        import waveaudit
        p,H,M,S,R=waveaudit.load(label,interim)
    else:
        p,H,M,S,R=partial(label)if interim else load(label)
    limit=LONG.get(label,120)
    assert p['seconds']==limit and sorted(set(a.values()))==M and len(S)==3
    if label=='halfhour':assert Path(label+'.json').read_bytes()==Path('divlong.json').read_bytes()
    if label=='pointclock':assert all(d['params']['range']==420 for d in H.values())
    if label=='matlong':
        from matlongplan import schedule
        assert p==schedule(a)
        from matcases import STANDARD
        assert len(STANDARD)==16
        assert len({v['family']for v in H.values()})==48
    T={(r['name'],r['seed'],r['method']):r for r in R}
    assert len(T)==len(H)*len(M)*3==len(R)
    keys=sorted(H);g=[group(label,H[h])for h in keys];n=np.array([H[h]['n']for h in keys])
    times=[t for t in LONG_STEPS if t<=limit] if label in LONG else sorted(set(STEPS+[anchor]))
    A=times.index(anchor)
    tag=label+('-partial'if interim else '')
    scores={};rows=[];units=[];curves=[];main=[];fam=[];sensitivity=[];routes=[]
    for name,m in a.items():
        Z=np.array([[[weight(T[h,s,m],t)for t in times]for s in S]for h in keys])
        assert (np.diff(Z,axis=2)<=0).all()and (Z[:,:,-1]<=n[:,None]).all()
        scores[name]=Z.mean(axis=1)
        for i,h in enumerate(keys):
            for j,s in enumerate(S):
                v=T[h,s,m];L=v['counts'];events=v['events'];r=H[h]
                if label=='matlong':
                    F=[x for x in L['record']if x[:2]==['F','route']]
                    assert F
                    geo=[x for x in F if x[2].startswith('m-')]
                    if geo:assert '|'in m and all(x[2]==m.split('|')[1]for x in geo)
                    routes.append(dict(name=h,seed=s,family=r['family'],tag=name,group='local16'if r['family']in STANDARD else'general32',
                        choice=F[0][2]if len(F)==1 else 'split',via=int(F[0][-2])if len(F)==1 else -1,setup=float(F[0][-1]),active=int(bool(geo)),
                        switches=len(F),first=events[0][0],weight=int(Z[i,j,-1]),bases=L['bases'],checks=L['checks'],quick=L['quick']))
                rows.append(dict(name=h,seed=s,family=r['family'],n=r['n'],k=r['k'],tag=name,job=v['job'],cpu=v['cpu'],
                    wall=v['wall'],first=events[0][0],last=max(t for t,w,u in events if t<=limit),words=len(events),
                    **{b:L.get(b)for b in ("bases","checks","quick","queries","trials")},**{'t'+str(t):int(w)for t,w in zip(times,Z[i,j])}))
    for f,b in pairs:
        Y=scores[f];X=scores[b]
        raw=Y-X;D=100*raw/n[:,None];change=D-D[:,[A]]
        G=np.hstack([raw,D,change]);v=G.mean(axis=0);lo,hi=ci(G,g,20000)
        lb,ub=bands(D,g)
        names=[H[h]['family']for h in keys]
        for j,t in enumerate(times):
            m=j+len(times);l=m+len(times)
            W=int((D[:,j]<0).sum());E=int((D[:,j]==0).sum());L=len(g)-E-W
            curves.append(dict(first=f,other=b,H=len(g),starts=3,seconds=t,first_mean=Y[:,j].mean(),other_mean=X[:,j].mean(),
                 raw=v[j],raw_lo=lo[j],raw_hi=hi[j],delta_pp=v[m],lo=lo[m],hi=hi[m],sim_lo=lb[j],sim_hi=ub[j],
                 wins=W,ties=E,losses=L,change=v[l],change_lo=lo[l],change_hi=hi[l]))
            for i,h in enumerate(keys):
                units.append(dict(first=f,other=b,name=h,family=names[i],n=int(n[i]),seconds=t,first_mean=Y[i,j],other_mean=X[i,j],delta_pp=D[i,j]))
            for u in sorted(set(names)):
                ids=[i for i,z in enumerate(names)if z==u]
                fam.append(dict(first=f,other=b,family=u,H=len(ids),seconds=t,first_mean=Y[ids,j].mean(),other_mean=X[ids,j].mean(),
                   delta_pp=D[ids,j].mean(),wins=int((D[ids,j]<0).sum()),ties=int((D[ids,j]==0).sum()),losses=int((D[ids,j]>0).sum())))
        for u,B,p0 in [('end',D[:,-1],2*len(times)-1),('change',change[:,-1],3*len(times)-1)]:
            if label=='matlong' and u=='change' and (f!='local'or b not in ('part','physical')):continue
            main.append(dict(first=f,other=b,H=len(g),contrast=u,anchor=anchor,delta_pp=v[p0],lo=lo[p0],hi=hi[p0],p_sign=sign(B)if not interim else None))
        if label=='matlong'and f=='local'and b in ('part','prior'):
            for test,inc,size in [('local16',True,96),('general32',False,192)]:
                idx=[i for i,family in enumerate(names)if (family in STANDARD)==inc]
                assert interim or len(idx)==size
                x=D[idx,-1]
                l1,u1=ci(x[:,None],[g[i]for i in idx],20000)
                main.append(dict(first=f,other=b,H=len(idx),contrast=test,anchor=anchor,delta_pp=x.mean(),lo=l1[0],hi=u1[0],p_sign=sign(x)if not interim else None))
        if label=='halfhour':
            idx=np.array([i for i,family in enumerate(names)if family not in TRIM])
            assert interim or len(idx)==150
            x=D[idx,-1]
            l1,u1=ci(x[:,None],[g[i]for i in idx],20000)
            main.append(dict(first=f,other=b,H=len(idx),contrast='rest',anchor=anchor,delta_pp=x.mean(),lo=l1[0],hi=u1[0],p_sign=sign(x)if not interim else None))
        for label0 in sorted(set(names)):
            ids=np.array([h!=label0 for h in names])
            sensitivity.append(dict(first=f,other=b,omitted=label0,H=ids.sum(),delta_pp=D[ids,-1].mean(),change=change[ids,-1].mean()))
        if label in ('pointlong','pointclock'):
            for rate in sorted(set(H[h]['params']['rate']for h in keys)):
                ids=np.array([H[h]['params']['rate']==rate for h in keys])
                sensitivity.append(dict(first=f,other=b,omitted='only-rate-'+str(rate),H=ids.sum(),delta_pp=D[ids,-1].mean(),change=change[ids,-1].mean()))
    write(tag+'-runs',rows);write(tag+'-curve',curves);write(tag+'-curvematrix',units);write(tag+'-family',fam)
    write(tag+'-leaves',sensitivity)
    if routes:
        write(tag+'-routes',routes)
        for u in ('local16','general32'):
            for code in a:
                B=[r for r in routes if r['group']==u and r['tag']==code]
                print('routing',u,code,sum(r['active']for r in B),'of',len(B))
    if not interim:
        if label in LONG:assert len(main)==(14 if label=='matlong'else 6)
        adj(main);write(tag+'-primary',main)
        for x in main:print('confirm',x['first'],x['other'],x['contrast'],*[round(x[k],6)for k in('delta_pp','lo','hi','p_holm')])
    for z in curves:
        if z['seconds']in ((anchor,300,600,1200,1800,3600)if label in LONG else(anchor,30,60,120)):print(z['first'],z['other'],z['seconds'],*[round(z[k],5)for k in ('first_mean','other_mean','delta_pp','lo','hi','wins','ties','losses')])
if __name__=="__main__":unit(sys.argv[1],'--partial'in sys.argv)
