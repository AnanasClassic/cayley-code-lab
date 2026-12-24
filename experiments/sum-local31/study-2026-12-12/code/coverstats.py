"""Recompute all ranks, words, coverage and paired statistics on the delivered records."""
from pathlib import Path
import math,csv,gzip,sys,json,collections,statistics,random
import numpy as np
from prepare import random_data,digest,canonical
import coveraudit,directaudit,calgo,layeraudit
from analysis import write
def trial_data(label):
    folder=Path('results',label)
    plan=json.loads((folder/'plan.json').read_text())
    meta={a['id']:a for a in plan['cases']}
    sec=plan['seconds'];methods=sorted(plan['groups'][0][2]);seen=set()
    by=collections.defaultdict(dict)
    for j,key in enumerate(plan['groups']):
        name,seed,l=key
        assert sorted(l)==methods and (name,seed)not in seen
        seen.add((name,seed));by[name][seed]=j
    assert set(meta)==set(by)
    assert len({tuple(sorted(x))for x in by.values()})==1
    assert len(list(folder.glob('*.json.gz')))==len(plan['groups'])
    binaries=collections.defaultdict(set)
    placements={};answers={};rows=[];status=collections.Counter()
    for name in sorted(meta):
        a=meta[name]
        if a['family']=='iid':
            raw=random_data(a['n'],a['k'],a['source'])
        else:raw=Path('inputs',a['id']+'.txt').read_bytes()
        assert digest(raw)==a['sha'] and canonical(raw)[2]==a['rref']
        info=coveraudit.gen(raw)
        assert info[0]==a['n']and len(info[2])==a['k']
        if label!='grid':genhash=digest(calgo.matrix(info))
        ref=set();observed=[];truth=None
        if a['k']<=20:truth=coveraudit.brute(info[2])
        for seed in sorted(by[name]):
            j=by[name][seed];rec=json.loads(gzip.decompress((folder/f'{j:05d}.json.gz').read_bytes()))
            assert rec['group']==plan['groups'][j] and sorted(rec['records'])==methods
            assert len(rec['cpu'])==1
            cpu=(rec['slurm'],rec['rank']);slot=(rec['host'],rec['cpu'][0])
            assert placements.setdefault(cpu,slot)==slot
            if label!='grid':assert rec['gen']==genhash
            for m in methods:
                r=rec['records'][m];elapsed=r['wall']
                binaries[m].add(r['binary'] if m.startswith('A-') else rec['extra'] if 'windows'in r else rec['binary'])
                base=m.removesuffix('cold')
                kind='';target=a['w'];plans=r.get('plans',[])
                if plans:kind=plans[-1].get('kind','plain')
                status[m,r['status']]+=1
                if label=='grid':
                    words=coveraudit.audit(info,r,m,truth,sec)
                    assert len(plans)<=1
                    if plans:assert plans[0]['w']==target
                    if r['status']!='timeout':
                        ref.add((r['d'],tuple(sorted(words))))
                    if words:observed.append((0,r['d']))
                elif m.startswith('A-'):
                    if r['status'] in ('exact','incorrect'):
                        assert 0<r['d']<=a['n'] and f"  {r['d']} "in r['last']
                        if r['status']=='exact':ref.add(r['d'])
                else:
                    if 'windows'in r:
                        import exaudit
                        exaudit.validate_case(info,r,base,truth,sec)
                        if r['seq']and r['seq'][-1]=='J':
                            win=r['windows'][-1]
                            kind={1:'triple',2:'complements',3:'uniform'}.get(win['special'],'mixed' if win['e']else 'windows')
                    else:directaudit.audit(info,r,base,truth,sec)
                    assert r['events']and r['status']in ('exact','timeout')
                    observed.append((r['lower'],r['d']))
                    if r['status']=='exact':ref.add(r['d'])
                ok=r['status']in ('exact','lower')and elapsed<=sec
                assert elapsed>0
                t=elapsed if ok else sec
                inside=r.get('inside',elapsed);ti=inside if r['status']in ('exact','lower')and inside<=sec else sec
                row=dict(name=name,n=a['n'],k=a['k'],family=a['family'],w=target,seed=seed,method=m,cap=sec,job=rec['slurm'],cpu=slot[1],wall=elapsed,status=r['status'],solved=int(ok),time=t,compute=ti,d=r['d'],lower=r.get('lower',0),plan=kind,B=plans[-1]['b']if plans else None,stages=len(plans),cost=r.get('cost',r.get('total_requested',0)),paid=r.get('completed',r.get('charged',0)),prep=r.get('setup',r.get('plan_time',0)),warm=r.get('probe_time',0),probe_d=r.get('after_probe'),first=r.get('first'),cuts=r.get('failures',0),upper_final=(r['d']if r['d']>0 else None))
                if 'extra'in rec:
                    windows=r.get('windows',[])
                    completed=[s for p in windows for s in p['steps']]
                    row.update(windows=len(windows),parts=sum(p['size']for p in windows),parity_sets=sum(p['e']for p in windows),
                        peak=max([0]+[v[11]for v in completed]),projected_words=sum(v[10]for v in completed),
                        builds=sum(v[6]for v in completed),queries=sum(v[7]for v in completed),encounters=sum(v[8]for v in completed),
                        hits=sum(v[9]for v in completed),proj_estimate=sum(p['ns']for p in windows))
                    if windows and r['seq'][-1]=='J':row['B']=windows[-1]['b']
                rows.append(row)
        assert len(ref)<=1,(name,ref)
        if ref:
            a0=next(iter(ref));d=a0[0]if label=='grid'else a0
            assert all(lo<=d<=hi for lo,hi in observed),(name,d,observed)
            if 'bch_t'in a.get('params',{}):assert d>=2*a['params']['bch_t']+1
            if 'inserted'in a.get('params',{}):assert d<=a['params']['inserted']
            answers[name]=d
        else:
            if observed:assert max(x[0]for x in observed)<=min(x[1]for x in observed)
    for job in {u[0]for u in placements}:
        used=[v for u,v in placements.items()if u[0]==job]
        assert len(used)==len(set(used))
    assert all(len(v)==1 for v in binaries.values())
    print('verified',label,len(meta),len(rows),'resolved',len(answers),'exact',sum(d>0 for d in answers.values()),'tasks',len(placements),sorted(set(x[0]for x in placements)))
    for r in rows:
        r.update(reference=answers.get(r['name']))
        if r['status']=='incorrect':assert r['reference']and r['reference']!=r['d']
    write(label+'-rows',rows)
    return rows
def bootstrap(x,groups,B=20000,sd=4183161):
    v=np.asarray(x);rng=np.random.default_rng(sd)
    g=collections.defaultdict(list)
    for i,k in enumerate(groups):g[k].append(i)
    sums=np.zeros((B,v.shape[1]))
    for c in g.values():
        idx=rng.integers(len(c),size=(B,len(c)))
        chunk=v[c]
        for j in range(v.shape[1]):sums[:,j]+=chunk[:,j][idx].sum(axis=1)
    return np.percentile(sums/len(v),[2.5,97.5],axis=0)
def paired_summary(label,rows,primary):
    allmethods=sorted({r['method']for r in rows})
    groups=collections.defaultdict(list);H={};rmap={}
    for x in rows:
        h=x['name'];H[h]=x
        rmap[h,x['method'],x['seed']]=x
    seeds=sorted({r['seed']for r in rows})
    vals='time solved compute'.split()
    mat={}
    for h in sorted(H):
        for m in allmethods:
            a=[rmap[h,m,i]for i in seeds]
            mat[h,m]=np.array([statistics.mean(r[p]for r in a)for p in vals]+[statistics.mean(math.log(r['time'])for r in a)])
    for h,x in sorted(H.items()):
        groups['all'].append(h)
        groups[('n'+str(x['n'])) if label=='grid' else x['family']].append(h)
        if label=='grid':
            rate=math.floor(10*x['k']/x['n'])
            groups[f'R{rate}'].append(h)
            groups['harder' if x['w']==__import__('numstudy').d0(x['n'],x['k'])else 'easier'].append(h)
    bad={x['name']for x in rows if x['status']=='incorrect'}
    if bad:groups['without_conflict']=[h for h in sorted(H)if h not in bad]
    out=[];comp=[]
    for group,hs in groups.items():
        g=[H[h]['n']if label=='grid'else H[h]['family']for h in hs]
        a=np.array([mat[h,primary]for h in hs])
        for m in allmethods:
            block=[rmap[h,m,j]for h in hs for j in seeds]
            b=np.array([mat[h,m]for h in hs])
            r=a-b
            win=(r[:,0]<-1e-14).sum();lose=(r[:,0]>1e-14).sum()
            rec=dict(group=group,method=m,matrices=len(hs),starts=len(block),complete=sum(x['solved']for x in block),incorrect=sum(x['status']=='incorrect' for x in block),complete_any=sum(any(rmap[h,m,j]['solved']for j in seeds)for h in hs),complete_all=sum(all(rmap[h,m,j]['solved']for j in seeds)for h in hs),capped_s=b[:,0].mean(),capped_compute=b[:,2].mean(),geo_s=np.exp(b[:,3].mean()),prep_median=statistics.median(r['prep']for r in block),warm_median=statistics.median(r['warm']for r in block),overrun_max=max(0,max(r['wall']-r['cap']for r in block)),overrun_p99=max(0,np.percentile([r['wall']-r['cap']for r in block],99)))
            if label!='grid' and not m.startswith('A-'):
                rec['mean_gap']=statistics.mean(u['d']-u['lower']for u in block)
                rec['warm_optima']=sum(u['reference']and u['probe_d']==u['reference']for u in block if u['reference'])
                rec['known_trials']=sum(bool(u['reference'])for u in block)
            out.append(rec)
            lo,hi=bootstrap(r[:,[0,1,3]],g,20000 if group=='all' else 3000)
            info=dict(group=group,primary=primary,other=m,n=len(hs),diff_s=r[:,0].mean(),lo=lo[0],hi=hi[0],diff_compute=r[:,2].mean(),delta_rate=r[:,1].mean(),rate_lo=lo[1],rate_hi=hi[1],relative=b[:,0].mean()/a[:,0].mean(),geo=np.exp(-r[:,3].mean()),geo_lo=np.exp(-hi[2]),geo_hi=np.exp(-lo[2]),wins=int(win),ties=int(len(hs)-win-lose),losses=int(lose))
            comp.append(info)
            if group=='all':
                print('%20s %5d %7.4f %+.5f [%+.5f,%+.5f] %5.2f %5.2f %3d/%3d/%3d'%(m,rec['complete'],rec['capped_s'],info['diff_s'],info['lo'],info['hi'],info['geo'],info['relative'],win,len(hs)-win-lose,lose),flush=True)
    write(label+'-totals',out);write(label+'-contrast',comp)
    if label=='grid':
        cmp=[]
        for h,x in H.items():
            r=dict(name=h,n=x['n'],k=x['k'],w=x['w'])
            for m in allmethods:
                costs={rmap[h,m,j]['cost'] for j in seeds}
                assert len(costs)==1,(h,m,costs)
                r[m]=costs.pop()
            assert r['optimal']<=r['hybrid']<=r['classic']
            cmp.append(r)
        write(label+'-costs',cmp)
        for m in ('classic','hybrid'):
            z=[r[m]/r['optimal']for r in cmp]
            print(m,'plan counts',sum(v>1 for v in z),round(statistics.geometric_mean(z),6),max(z))
    else:
        z=collections.Counter(r['plan']for r in rows if r['method']==primary)
        print('choice',z)
if __name__=='__main__':
    for label in sys.argv[1:]:
        data=trial_data(label)
        p=json.loads(Path('results',label,'plan.json').read_bytes())
        paired_summary(label,data,p.get('primary','optimal'if label=='grid'else 'expanded'if label=='projdev'else 'combined'))
