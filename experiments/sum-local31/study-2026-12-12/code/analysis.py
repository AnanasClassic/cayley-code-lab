"""Paired statistics at the instance level. No event after its cap enters a weight."""
import sys,math,json,csv,statistics as st,hashlib
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from stats import data,META,weight,verify
from holdout import SD,SUM,SA,MLP
from sparserun import inputs
T=Path('tables');T.mkdir(exist_ok=True)
def write(title,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (T/(title+'.csv')).open('w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        for row in rows:
            writer.writerow({k:(f'{v:.10g}' if np.isfinite(v) else '') if isinstance(v,(float,np.floating)) else v for k,v in row.items()})
def strata(h):
    m=META[h]
    if m['stage'] in ('blind','long60','val','tune'):return (m['n'],m['k'])
    if 'J'in m:return (m['family'],m['J'],m['L'],m['z'])
    return (m['family'],)
def paired(blocks,labels=None,sims=20000,seed=85771023):
    # Reuse one sign and one draw for all repeated starts on an instance.
    assert blocks
    a=sorted(blocks)
    units=np.array([np.mean(blocks[h]) for h in a])
    raw=np.array([x for k in a for x in blocks[k]])
    group=defaultdict(list)
    for i,h in enumerate(a):group[strata(h) if labels is None else labels(h)].append(i)
    rng=np.random.default_rng(seed)
    sums=np.zeros(sims)
    for b in group.values():
        idx=rng.integers(len(b),size=(sims,len(b)))
        sums+=units[b][idx].sum(axis=1)
    lo,hi=np.percentile(sums/len(units),[2.5,97.5])
    return dict(n=len(units),trials=len(raw),delta=units.mean(),lo=lo,hi=hi,wins=int((units<0).sum()),ties=int((units==0).sum()),losses=int((units>0).sum()),run_win=int((raw<0).sum()),run_tie=int((raw==0).sum()),run_loss=int((raw>0).sum()),resampling_cells=len(group))
def randomization(blocks):
    # Exact sign randomization, integer differences, equal repetitions.
    assert len(set(map(len,blocks.values())))==1
    v=Counter({0:1})
    for h in sorted(blocks):
        a=sum(blocks[h]);w=Counter()
        for u,n in v.items():w[u+a]+=n;w[u-a]+=n
        v=w
    actual=abs(sum(sum(z)for z in blocks.values()))
    den=2**len(blocks)
    assert sum(v.values())==den
    return sum(n for x,n in v.items()if abs(x)>=actual)/den
def endpoints(label,sparse=None,primary=SD):
    if sparse:inputs(sparse)
    p,d=data(label)
    meta=json.load(open(T/'thresholds.json'))
    exact={v['name']:int(v['d'])for v in csv.DictReader(open(T/'cycles.csv'))}
    cap=p['seconds'];index={};by=defaultdict(list)
    methods=sorted(p['groups'][0][2])
    if label=='policy':primary='sd-0-14-4-50-1'
    if primary not in methods:primary=methods[0]
    for h,i,m in p['groups']:assert sorted(m)==methods
    assert len(d)==len(p['groups'])*len(methods)
    for row in d:
        h=row['name'];i=row['seed'];m=row['method'];a=META[h]
        k=(h,i,m);assert k not in index
        index[k]=row
        assert len(row['cpu'])==1 and row['wall']>=.97*cap
        if h in exact:assert all(w>=exact[h] for _,w,_ in row['events'])
        by[h,i].append(row)
    for key,v in by.items():
        assert len({(r['host'],tuple(r['cpu'])) for r in v})==1
        assert len(v)==len(methods)
    def target(h):
        a=META[h]
        if h in exact:return exact[h],'exact'
        if label in ('blind','long60'):return meta[f"{a['n']}-{a['k']}"]['target'],'tune-median'
        return a['target'],a['target_kind']
    def first(r,t):
        w,_=target(r['name'])
        if w is None:return float('nan'),float('nan')
        u=min([u for u,q,_ in r['events'] if u<=t and q<=w]+[float('inf')])
        return int(u<=t),min(u,t)
    if label=='catalog':
        families={'all':list(by),'exact':[k for k in by if target(k[0])[1]=='exact'],'bound':[k for k in by if target(k[0])[1]!='exact']}
    elif label in ('other','policy') or sparse:
        arr={h:(META[h]['stage'] if label=='policy' else META[h]['family'])for h,_ in by}
        families={'all':list(by)} if sparse else {}
        for val in sorted(set(arr.values())):families[val]=[k for k in by if arr[k[0]]==val]
        if sparse:
            for J,L in sorted(set((META[h]['J'],META[h]['L'])for h,_ in by)):
                families[f'J{J}L{L}']=[k for k in by if META[k[0]]['J']==J and META[k[0]]['L']==L]
    else:families={'all':list(by)}
    groups=[]
    for h,i in sorted(by):
        a=META[h]
        rec=dict(name=h,seed=i,n=a['n'],k=a['k'],family=a['family'],target=target(h)[0],kind=target(h)[1])
        for method in methods:rec[method]=weight(index[h,i,method],cap)
        groups.append(rec)
    write(label+'-runs',groups)
    detail=[];summ=[];costs=[]
    ts=sorted(set(x for x in (.1,.25,.5,1,2,4,8,15,30,cap)if x<=cap))
    for mode in methods:
        v=[index[h,i,mode]for h,i in by]
        cost=np.array([r['wall']-cap for r in v])
        extra=[r['qdist_warmup']for r in v if 'qdist_warmup'in r]
        trials=lambda key:st.median(r['counts'].get(key,0)/r['wall']for r in v)
        learn=[r['counts']['learn']for r in v if 'learn'in r['counts']]
        costs.append(dict(method=mode,n=len(v),hosts=' '.join(sorted(set(r['host']for r in v))),cpu_count=len({(r['host'],tuple(r['cpu']))for r in v}),overrun_median=st.median(cost),overrun_max=max(cost),overrun_p99=np.percentile(cost,99),after=sum(u>cap for r in v for u,_,_ in r['events']),no_result=sum(weight(r,cap)>META[r['name']]['n']for r in v),bases_s=trials('bases'),checks_s=trials('checks'),trials_s=trials('trials'),training_ms=st.mean(1000*(x[1]+x[2])for x in learn)if learn else None))
    write(label+'-timing',costs)
    for block,keys in families.items():
        if not keys:continue
        for t in ts:
            for m in methods:
                a=[index[h,i,m]for h,i in keys]
                v=[weight(r,t)for r in a]
                y=[first(r,t)for r in a]
                detail.append(dict(group=block,method=m,cap=t,runs=len(a),mean_weight=st.mean(v),success=st.mean(u[0]for u in y),rmst=st.mean(u[1]for u in y),unanswered=sum(w>META[r['name']]['n']for w,r in zip(v,a))))
        for m in methods:
            pairs=defaultdict(list)
            for h,i in keys:pairs[h].append(weight(index[h,i,primary],cap)-weight(index[h,i,m],cap))
            lookup=None if label in ('blind','long60','spconfirm') else lambda h:None
            extra=dict(p_sign=randomization(pairs))if label in ('blind','long60','spconfirm') else {}
            summ.append(dict(group=block,primary=primary,other=m,mean_primary=st.mean(weight(index[h,i,primary],cap)for h,i in keys),mean_other=st.mean(weight(index[h,i,m],cap)for h,i in keys),**paired(pairs,lookup),**extra))
    write(label+'-paired',summ);write(label+'-curves',detail)
    if label in ('blind','long60'):
        records=[]
        for cell in sorted(set(strata(h)for h,i in by)):
            keys=[(h,i)for h,i in by if strata(h)==cell]
            n,k=cell;rec=dict(n=n,k=k,runs=len(keys))
            for m in methods:rec[m]=st.mean(weight(index[h,i,m],cap)for h,i in keys)
            rec['difference']=rec[SD]-rec[SUM];records.append(rec)
        write(label+'-cells',records)
    print(label,len(by),len(d),len(methods),sorted(set(r['slurm']for r in d)),sum(cost['no_result'] for cost in costs),'unanswered at end')
    for s in summ:
        if s['other'] in [SUM,SA,MLP] and s['group'] in ('all','val','public'):
            print(s['group'],s['other'],*[round(s[k],5)for k in ('mean_primary','mean_other','delta','lo','hi','wins','ties','losses')],s.get('p_sign'))
if __name__=="__main__":
    for name in sys.argv[1:]:endpoints(name)
