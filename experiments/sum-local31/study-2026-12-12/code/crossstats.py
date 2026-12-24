"""Post-hoc factorial audit. Positive signs here denote a reduction in relative weight."""
from itertools import permutations,combinations
from panostats import load,ci,sign,weight,write
from uniplan import u
import numpy as np
def analyze():
    p,meta,ms,seeds,rows=load('cross')
    def method(s):return u(d=int('D'in s),s=5,a=1,struct=int('R'in s)+2*int('C'in s))
    factors='DRC';points=[''.join(s)for i in range(4)for s in combinations(factors,i)]
    assert {method(s)for s in points}|{'degree'}==set(ms)
    idx={(r['name'],r['seed'],r['method']):r for r in rows};names=sorted(meta)
    families=np.array([meta[h]['family']for h in names]);n=np.array([meta[h]['n']for h in names])
    groups={'all':np.ones(len(names),dtype=bool)}
    groups.update({q:families==q for q in sorted(set(families))})
    groups['visible']=np.isin(families,['permutations','irregular','swaps','qc-sparse'])
    groups['other']=~(groups['visible']|np.isin(families,['mixed-rows','direct-sum']))
    groups['without-sum-mix']=~np.isin(families,['mixed-rows','direct-sum'])
    out=[];detail=[];diag=[];sums=[]
    def chosen(x):
        f=[d for d in x['counts'].get('record',[])if d[0]=='F'and d[1]=='u']
        return len(f),int(sum(int(d[3])for d in f)),sum(int(d[2])for d in f)
    for h in names:
        for seed in seeds:
            tab=idx[h,seed,'degree']
            for point in points:
                r=idx[h,seed,method(point)]
                parts,rest,sparse=chosen(r)
                diag.append(dict(name=h,seed=seed,family=meta[h]['family'],regime=point or 'base',
                                 parts=parts,recover=rest,sparse=sparse,weight=weight(r,p['seconds']),
                                 baseline=weight(tab,p['seconds']),other=tab['counts']['chosen'],
                                 bases=r['counts']['bases'],checks=r['counts']['checks'],cpu=r['cpu'],job=r['job']))
    for cap in [p['seconds'],1.,.1]:
        def w(m):return np.array([[weight(idx[h,s,m],cap)for s in seeds]for h in names])
        tab={frozenset(t):w(method(t)) for t in points}
        def val(t):return tab[frozenset(t)]
        ref=w('degree')
        data={'total':ref-val(factors),'residual':ref-val(''),'common':val('')-val(factors)}
        for a in factors:
            marginal=[]
            for perm in permutations(factors):
                before=perm[:perm.index(a)]
                marginal.append(val(before)-val(before+(a,)))
            data[a]=np.mean(marginal,axis=0)
            data['at-base-'+a]=val('')-val(a)
            data['at-full-'+a]=val(factors.replace(a,''))-val(factors)
        assert np.allclose(data['D']+data['R']+data['C']+data['residual'],data['total'])
        for a,b in combinations(factors,2):
            x=factors.replace(a,'').replace(b,'')
            def inter(s):return val(s+a)+val(s+b)-val(s)-val(s+a+b)
            data['interaction-'+a+b]=.5*(inter('')+inter(x))
        data['structure-at-L']=val('D')-val(factors)
        data['structure-at-S']=val('')-val('RC')
        data['structure-total']=data['R']+data['C']
        for q in points:data['vs-'+(q or 'base')]=val(q)-val(factors)
        keys=list(data);W=np.column_stack([d.mean(axis=1)for d in data.values()]);X=100.*W/n[:,None]
        for i,h in enumerate(names):
            detail.append(dict(name=h,family=families[i],n=n[i],cap=cap,degree=ref[i].mean(),
                               **{(q or 'base'):val(q)[i].mean()for q in points},
                               **{'gain-'+k:X[i,j]for j,k in enumerate(keys)}))
        for key,mask in groups.items():
            if cap!=p['seconds']and key!='all':continue
            mat=X[mask];F=families[mask]
            lo,hi=ci(mat,F,20000 if key=='all'else 5000)
            for j,a in enumerate(keys):
                v=mat[:,j];y=W[mask,j];r=dict(group=key,cap=cap,effect=a,mean_pp=v.mean(),lo=lo[j],hi=hi[j],mean_weight=y.mean(),H=len(v),wins=int(sum(v>1e-10)),ties=int(sum(abs(v)<=1e-10)),losses=int(sum(v< -1e-10)))
                if key=='all'and cap==p['seconds'] and a in('total','common','D','C','R','residual'):
                    r['p_sign']=sign(v)
                out.append(r)
                if key=='all'and cap==p['seconds']and not a.startswith('vs-'):print(a,*(round(x,6)for x in(v.mean(),lo[j],hi[j],y.mean())),r['wins'],r['ties'],r['losses'])
            for point in points+['degree']:
                r=ref if point=='degree'else val(point)
                sums.append(dict(group=key,cap=cap,arm=point or 'base',weight=r[mask].mean(),pp=np.mean(100*r[mask]/n[mask,None])))
    write('cross-effects',out);write('cross-matrix',detail);write('cross-detail',diag);write('cross-arms',sums)
if __name__=='__main__':analyze()
