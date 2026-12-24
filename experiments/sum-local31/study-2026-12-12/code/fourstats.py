from fouraudit import audit,write,ci,plans
from collections import defaultdict
import math,numpy as np
def summarize(rows):
    by={(r['name'],r['c'],r['method'],r['build']):r for r in rows}
    assert len(by)==len(rows)
    for r in rows:
        if r['method']=='reuse':r['logical']=r['m']*(r['m']-1)//2-4
        if r['method']=='seven':
            assert r['matches']>=r['card']
        else: assert r['matches']==r['card']
    write('fourtest-layers',rows)
    ans=[];overview=[];methods=list(plans(32,4))
    for arch in ['native','scalar']:
        for primary in ['unique','seven','sweep','path','sweeppath','reuse','self']:
            for group in ('all',4,8,12,16,20):
                sample=[r for r in rows if r['build']==arch and r['method']==primary and (group=='all' or r['c']==group)]
                cols=['wall','cpu','records','logical','peak']
                agg=defaultdict(list);sums=defaultdict(list)
                for r in sample:
                    v=[]
                    for m in methods:
                        b=by[r['name'],r['c'],m,arch]
                        v.extend(math.log(b[x]/r[x])for x in cols)
                        sums[m].append(b)
                    agg[r['name'],r['family']].append(v)
                X=np.array([np.mean(lst,axis=0) for lst in agg.values()])
                assert X.shape==(96,50)
                lo,hi=np.exp(ci(X,[key[1]for key in agg],20000))
                ratio=np.exp(X.mean(axis=0))
                for j,m in enumerate(methods):
                    w=j*len(cols)
                    t=dict(group=group,primary=primary,compared=m,build=arch,H=len(agg),layers=len(sample),
                        wins=int(sum(X[:,w]>0)),ties=int(sum(X[:,w]==0)),losses=int(sum(X[:,w]<0)))
                    for i,k in enumerate(cols):t.update({k:ratio[w+i],k+'_lo':lo[w+i],k+'_hi':hi[w+i]})
                    ans.append(t)
                    if primary=='unique':
                        stats={x:sum(v[x]for v in sums[m])for x in (*cols,'encounters','tests','matches','card')}
                        v=dict(group=group,build=arch,method=m,layers=len(sample),**stats)
                        v['duplicate']=v['tests']/v['card']
                        v['mean_us']=1e6*stats['wall']/len(sample)
                        v['geo_us']=1e6*math.exp(np.mean([math.log(z['wall'])for z in sums[m]]))
                        overview.append(v)
                        if group=='all':
                            print(arch,m,'time ratio', *(round(t[x],5)for x in ('wall','wall_lo','wall_hi','records','peak')),
                                t['wins'],t['losses'],'geo_us',round(v['geo_us'],2),'duplicate',round(v['duplicate'],3),flush=True)
    write('fourtest-overview',overview);write('fourtest-contrasts',ans)
if __name__=='__main__':summarize(audit())
