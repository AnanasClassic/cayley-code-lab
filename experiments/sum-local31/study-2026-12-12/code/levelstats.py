from levelrun import check,design
from analysis import write
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from collections import defaultdict
from exact_run import digest
import json,csv
def mass(q):
    # q[...,a,0] upward and q[...,a,1] downward total conductance
    ratios=np.log(q[..., :-1,0])-np.log(q[...,1:,1])
    logZ=np.concatenate([np.zeros_like(ratios[...,:1]),np.cumsum(ratios,axis=-1)],axis=-1)
    return np.exp(logZ-np.logaddexp.reduce(logZ,axis=-1,keepdims=True))
def exact_small():
    r=[{k:int(v)for k,v in x.items()}for x in csv.DictReader(open('tables/smalllaw.csv'))]
    rec=json.load(open("tables/base-counterexample.json"))
    for m in ['subsets','bases']:
        v=[sum(x[m]*x['phi']**j for x in r)for j in range(2)]
        u=[sum(x[m]*x['phi']**j for x in r if x['a']==2) for j in range(2)]
        a=F(u[1],u[0])-F(v[1],v[0])
        assert a==F(rec["subsets"if m=="subsets"else "conditional"])
        if m=='bases':assert [*v,*u]==[rec['bases'],rec['sum_phi_all'],rec['event'],rec['sum_phi_event']]
    output={}
    for b in (0,25,50,75):
        v=np.zeros(6)
        for x in r:
            if x['bases']:v[x['a']]+=x['bases']*np.exp(.01*b*(x['phi']-40))
        output[b]=v/v.sum()
    return output
def main():
    report=defaultdict(list)
    checked=set()
    for i,job in enumerate(design()):
        q=json.loads(Path('results/levels',f'{i:04d}.json').read_text())
        assert q['case']==list(job)
        k,s,b,rep,burn,ticks,step=job
        h,t=q['cmd'][1:3]
        if (h,t) not in checked:check(h,t);checked.add((h,t))
        assert digest(h)==q['input'] and digest(t)==q['targets']
        a=np.array([list(map(float,x.split()))for x in q['output'].splitlines()])
        assert np.all(a[:,0]==s)and np.all(a[:,1]==i+96812031)and np.allclose(a[:,2],b/100)
        assert np.all(a[:,3]==np.arange(len(a)))and np.all(a[:,4]==len(a)-np.arange(len(a)))
        assert (a[:-1,5]>0).all() and (a[1:,6]>0).all() and a[0,6]==a[-1,5]==0
        report[k,s,b].append(a[:,5:9])
    exact=exact_small();rows=[];bins=[]
    for (k,s,b),v in sorted(report.items()):
        arr=np.array(v);pred=mass(arr.mean(axis=0))
        pp=mass(arr)
        # dispersion across chains is a convergence diagnostic, not a guarantee
        # of equilibration or a confidence interval for the exact target.
        j=np.log10(pp[:,-4])
        rec=dict(tag=k,orbit=s,beta=b/100,repeats=len(arr),p4=pred[-4],log10=np.log10(pred[-4]),sd_log=j.std(ddof=1),lowest=j.min(),highest=j.max(),
                 energy_at_4=arr[:,-4,2].mean(),energy_uncond=pred@arr[:,:,2].mean(axis=0),average_free=pred@np.arange(len(pred),0,-1),energy_shift=arr[:,-4,2].mean()-pred@arr[:,:,2].mean(axis=0))
        if k=='tiny':
            rec['tv']=.5*np.abs(pred-exact[b]).sum()
            print('tiny',b,'TV',round(rec['tv'],5),'P4 exact/estimated',round(exact[b][-4],5),round(pred[-4],5))
        rows.append(rec)
        for i,item in enumerate(pred):
            bins.append(dict(tag=k,orbit=s,beta=b/100,intersection=i,free=len(pred)-i,mass=item,exact=exact[b][i]if k=='tiny'else None,energy=arr[:,i,2].mean(),plus=arr[:,i,0].mean(),minus=arr[:,i,1].mean()))
    write('levelsummary',rows);write('levelbins',bins)
    for k in ('regular','extended'):
        for b in (0,.25,.5,.75):
            group=[a for a in rows if a['tag']==k and a['beta']==b]
            if group:
                print(k,b,'log10(p4),sd,shift:',*[round(float(np.median([a[t]for a in group])),4) for t in ('log10','sd_log','energy_shift')])
if __name__=="__main__":main()
