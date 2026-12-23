from sweepaudit import audit,write,ci,plans
from collections import defaultdict, Counter
import math,numpy as np,csv,json
from pathlib import Path
def summarize(rows):
    # Independent plan equality check
    def windows(label):
        p=json.loads(Path('results',label,'plan.json').read_bytes())
        return {(s['name'],s['seed'],v['t']):v['U'] for s in p['groups']for v in s['views']}
    assert windows('sweeptest')==windows('joinfair')
    totals=Counter()
    for r in csv.DictReader(open('tables/joinfair-layers.csv')):
        if r['build']=='native'and r['method']in ('path','dp','fixed','faces'):totals[r['name']]+=float(r['wall'])
    omit={h for h,t in totals.most_common(3)}
    print('sensitivity omission:',sorted(omit))
    by=defaultdict(dict)
    for r in rows:
        k=(r['name'],r['seed'],r['t'],r['build'])
        assert r['method']not in by[k]
        by[k][r['method']]=r
    methods=list(plans(65,6));assert len(methods)==15
    for v in by.values():
        assert set(v)==set(methods)
        for base in ('fixed','faces','path','dp'):
            for pref in ['sweep-']+(['link-'] if base!='dp' else []):
                assert all(v[base][z]==v[pref+base][z]for z in ('d','tests','matches','probes','builds','peak'))
        assert v['roll']['matches']==v['roll-small']['matches']
        assert v['path']['records']==v['path']['minimal']
        assert len({r['d'] for r in v.values()})==1
    oracles={'best-path':['path','link-path','sweep-path','dp','sweep-dp'],
             'best-fixed':['fixed','link-fixed','sweep-fixed'],
             'best-faces':['faces','link-faces','sweep-faces','sweep-face1'],
             'best-rest':[k for k in methods if k not in ('path','link-path','sweep-path','dp','sweep-dp')],
             'best-roll':['roll','roll-small','anchor']}
    for v in by.values():
        for key,kinds in oracles.items():v[key]=min([v[k]for k in kinds],key=lambda r:r['wall'])
    ans=[];overview=[]
    for arch in ['native','scalar']:
        for group in ('all',5,6,7,8,'lighter','even','odd'):
            sample=[]
            for (name,seed,t,build),vals in by.items():
                if arch==build and (t==group or group=='all' or group==('odd' if t%2 else 'even') or (group=='lighter'and name not in omit)):sample.append(vals)
            for name in methods+list(oracles):
                picks=[v[name]for v in sample]
                overview.append(dict(build=arch,group=group,method=name,H=len(set(x['name']for x in picks)),views=len(picks),
                                    wall=sum(x['wall']for x in picks),cpu=sum(x['cpu']for x in picks),
                                    geo=math.exp(np.mean([math.log(x['wall'])for x in picks])),
                                    matches=sum(x['matches']for x in picks),records=sum(x['records']for x in picks),peak=max(x['peak']for x in picks),
                                    choices=str(dict(Counter(x['method']for x in picks)))))
            for primary in ('sweep-path','best-path','path','sweep-face1','roll'):
                if primary=='best-path':ms=list(oracles)
                elif primary=='sweep-path':ms=methods+list(oracles)
                elif primary=='path':ms=['fixed','faces','dp','link-path','sweep-path','sweep-fixed','sweep-face1']
                elif primary=='sweep-face1':ms=['sweep-faces','link-faces','faces']
                else:ms=['anchor','roll-small','sweep-path']
                cols=['wall','cpu','records','peak','encounters','tests']
                agg=defaultdict(list);sums=defaultdict(list)
                for vals in sample:
                    r=vals[primary];line=[]
                    for m in ms:
                        b=vals[m]
                        line.extend(math.log(max(1e-12,b[x])/max(1e-12,r[x]))for x in cols)
                        sums[m].append(b)
                    agg[r['name'],r['family']].append(line)
                X=np.array([np.mean(lst,axis=0) for lst in agg.values()])
                assert X.shape==((93 if group=='lighter'else 96),len(cols)*len(ms))
                lo,hi=np.exp(ci(X,[key[1]for key in agg],20000))
                ratio=np.exp(X.mean(axis=0))
                for j,m in enumerate(ms):
                    w=j*len(cols)
                    t=dict(group=group,primary=primary,compared=m,build=arch,H=len(agg),layers=len(sample),
                        wins=int(sum(X[:,w]>0)),ties=int(sum(X[:,w]==0)),losses=int(sum(X[:,w]<0)))
                    for i,k in enumerate(cols):t.update({k:ratio[w+i],k+'_lo':lo[w+i],k+'_hi':hi[w+i]})
                    t['wall_sum']=sum(v[m]['wall'] for v in sample)/sum(v[primary]['wall']for v in sample)
                    ans.append(t)
                    if group=='all' and ((primary=='sweep-path' and (arch=='native' or m in ('sweep-fixed','sweep-faces','sweep-face1')))or (primary=='best-path'and m=='best-rest')):
                        print(arch,primary,m,'ratio', *(round(t[x],5)for x in ('wall','wall_lo','wall_hi','wall_sum','records','peak')),t['wins'],t['losses'],flush=True)
    write('sweeptest-overview',overview);write('sweeptest-contrasts',ans)
if __name__=='__main__':summarize(audit())
