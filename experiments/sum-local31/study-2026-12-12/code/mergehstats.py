from mergehaudit import audit,write,ci
import sys,math,collections
from pathlib import Path
import numpy as np
from panostats import sign
def analyze(label):
    rows=audit(label)
    grid=collections.defaultdict(dict)
    for r in rows:
        k=(r['name'],r['seed'],r['t'],r['build'])
        assert r['method']not in grid[k]
        grid[k][r['method']]=r
    methods=sorted(next(iter(grid.values())))
    assert all(sorted(v)==methods for v in grid.values())
    for k,v in grid.items():
        assert len({r['matches'] for r in v.values()})==1
        for base in ('one','vol','three','priced'):
            for col in ('builds','probes','peak','encounters','matches','d','cuts','acts'):
                assert v[base][col]==v['bare-'+base][col]
        if 'priced'in v:
            for a in ('one','vol','three','union','incremental'):
                if a in v:assert v['priced']['ns']<=v[a]['ns']*(1+1e-8)
            if 'union'in v:assert abs(min(v['three']['ns'],v['vol']['ns'])-v['union']['ns'])<1.e-6*v['union']['ns']
        if 'auto'in v and 'priced'in v and k[2]>5:assert v['auto']['ns']==v['priced']['ns']
    O=[];results=[];detail=[]
    for arch in sorted({k[-1]for k in grid}):
        for group in ['all',*sorted({k[2]for k in grid}),'repeated','other','t7+','odd','even']:
            sample=[v for (name,seed,t,build),v in grid.items()if build==arch and (group in (t,'all','odd' if t%2 else 'even','repeated' if next(iter(v.values()))['family']=='repeated'else 'other') or (group=='t7+' and t>=7))]
            if not sample:continue
            for meth in methods:
                rs=[v[meth]for v in sample];quality=[x for x in rs if x.get('ns')]
                total=sum(x['wall']for x in rs);cp=sum(x['cpu']for x in rs)
                geo=math.exp(np.mean([math.log(x['wall'])for x in rs]));terms=sum(x['records']for x in rs)
                O.append(dict(arch=arch,group=group,method=meth,layers=len(rs),time=total,cpu=cp,geo=geo,records=terms,
                      hist=sum(x['hist']for x in quality),joins=sum(x['joins']for x in quality),
                      pred=sum(x['ns']for x in quality)*1e-9,actual=sum(x['wall']for x in quality)))
            for primary in ('auto','priced','parity','union','incremental','fast','switch','learned','bare-vol','bare-priced','vol'):
                if primary not in methods:continue
                cols=['wall','cpu','records','peak','encounters']
                agg=collections.defaultdict(list)
                for v in sample:
                    r=v[primary];line=[]
                    for method in methods:
                        b=v[method];line+= [math.log(max(1.e-12,b[c])/max(1.e-12,r[c]))for c in cols]
                    agg[r['name'],r['family']].append(line)
                X=np.array([np.mean(lst,axis=0)for lst in agg.values()])
                lo,hi=np.exp(ci(X,[key[1]for key in agg],20000));ratio=np.exp(X.mean(axis=0))
                for i,meth in enumerate(methods):
                    if meth==primary:continue
                    a=len(cols)*i
                    w=sum(X[:,a]>0);tie=sum(X[:,a]==0)
                    t=sum(v[meth]['wall'] for v in sample)/sum(v[primary]['wall']for v in sample)
                    pvalue=None
                    if group=='all' and arch=='native' and primary in ('vol','priced','bare-vol','bare-priced','switch')and meth in ('bare-one','bare-three','bare-vol','three','parity','vol','sweep-path','sweep-faces','priced'):pvalue=sign(X[:,a])
                    res=dict(arch=arch,group=group,primary=primary,control=meth,H=len(agg),layers=len(sample),ratio=ratio[a],lo=lo[a],hi=hi[a],W=w,T=tie,L=len(X)-w-tie,p=pvalue,total_ratio=t,
                               **dict(zip(cols[1:],ratio[a+1:a+len(cols)])))
                    results.append(res)
                    if arch=='native'and (group=='all'and primary in ('auto','priced','fast','switch') or group in (5,6,7,8,'repeated','other') and primary in ('priced','fast') and meth in('union','sweep-path','parity','uniform')):
                        print(group,primary,meth,*[round(x,4)for x in(ratio[a],lo[a],hi[a],t)],f'{w}/{len(agg)}',flush=True)
                    if group=='all':
                        for j,(name,fam)in enumerate(agg):
                            detail.append(dict(arch=arch,primary=primary,control=meth,name=name,family=fam,logratio=X[j,a]))
    write(label+'-summary',O);write(label+'-contrast',results);write(label+'-detail',detail)
    for g in ('repeated','other'):
        z=[x for x in rows if x['method']=='priced'and x['build']=='native' and (x['family']=='repeated')==(g=='repeated')]
        if not z:continue
        for key in ('expected','estimated'):
            err=[max((r[key]+1)/(r['card']+1),(r['card']+1)/(r[key]+1))for r in z]
            print(g,key,'median,max,90pct',np.quantile(err,[.5,1,.9]),'layers',len(err))
if __name__=='__main__':analyze(sys.argv[1]if len(sys.argv)>1 else 'mergehold')
