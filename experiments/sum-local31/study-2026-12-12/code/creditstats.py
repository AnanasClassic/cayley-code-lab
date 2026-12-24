from creditlog import *
from gateholdstats import holm
from coverstats import bootstrap
from panostats import sign
from math import log
import numpy as np
def main():
    label='credit';rows=analyze(label);assert len(rows)==4800
    table={(v['name'],v['method'],v['run']):v for v in rows}
    keys=sorted(set(x[0]for x in table));assert len(keys)==160
    families={v['name']:v['family']for v in rows}
    pairs=[('proof2','proof1'),('proof2','proof3'),('count2','count1'),('count2','count3'),
           ('proof2','proof0'),('count2','count0'),('scalar2','scalar3'),('proof3','proof1'),('count3','count1')]
    primary=[];delta=[];allrows=[]
    for i,(tag,other)in enumerate(pairs):
        H=sorted(families);F=np.array([families[h]for h in H])
        def key(attr,t):
            return np.array([[table[h,t,j][attr]for j in range(3)]for h in H],float)
        a=key('time',tag);b=key('time',other)
        x=key('finished',tag);y=key('finished',other)
        aw=key('work',tag);bw=key('work',other)
        both=(x==1)&(y==1)
        assert np.all(aw[both]<=bw[both]),(tag,other)
        if other.endswith('3') and tag.endswith('2'):
            for z,h in enumerate(H):
                if F[z]=='cis2':assert np.all(aw[z,both[z]]==bw[z,both[z]])
        diff=(a-b).mean(axis=1);rat=np.log(b/a).mean(axis=1)
        for h,z,t in zip(H,diff,rat):delta.append(dict(name=h,method=tag,other=other,family=families[h],diff=z,log=t))
        for family in ['all',*sorted(set(F))]:
            sel=F==family if family!='all'else np.ones(len(F),dtype=bool)
            avg=diff[sel]
            lo,hi=bootstrap(np.stack([avg,rat[sel]],axis=1),F[sel],20000 if family=='all'else 4000)
            use=(sel[:,None])&(x==1)&(y==1)
            rec=dict(family=family,method=tag,other=other,H=sum(sel),s=a[sel].mean(),control_s=b[sel].mean(),
                 delta=avg.mean(),lo=lo[0],hi=hi[0],geo=math.exp(rat[sel].mean()),geo_lo=math.exp(lo[1]),geo_hi=math.exp(hi[1]),
                 solved=int(x[sel].sum()),other_solved=int(y[sel].sum()),wins=sum(avg<0),ties=sum(avg==0),loss=sum(avg>0),
                 omit_min=(avg.sum()-avg.min())/(len(avg)-1),omit_max=(avg.sum()-avg.max())/(len(avg)-1),
                 both=use.sum(),work=int(aw[use].sum()),work_other=int(bw[use].sum()),smaller=int((aw[use]<bw[use]).sum()))
            if family=='all':
                rec['p']=sign(avg)
                if i<4:primary.append(rec)
                print('primary'if i<4 else 'secondary',tag,other,*[round(rec[k],6)for k in ('s','control_s','delta','lo','hi','geo','p','omit_min')],rec['wins'],rec['ties'],rec['loss'],rec['solved'],rec['other_solved'],rec['work'],rec['work_other'])
            allrows.append(rec)
    assert len(primary)==4
    save(label+'-primary',holm(primary))
    for r in primary:print(r['method'],r['other'],round(r['holm'],7))
    for r in allrows:r.setdefault('p',None);r.setdefault('holm',None)
    save(label+'-comparisons',allrows);save(label+'-differences',delta)
    answers=[]
    for h in keys:
        v=[x for x in rows if x['name']==h]
        lo=max(x['lower']for x in v);hi=min(x['upper']for x in v)
        counts={x['num'] for x in v if x.get('num')}
        assert lo<=hi and len(counts)<=1
        answers.append(dict(name=h,family=families[h],n=v[0]['n'],k=v[0]['k'],lower=lo,upper=hi,A=next(iter(counts),None)))
    print('answers',sum(x['lower']==x['upper']for x in answers),'enumerated',sum(bool(x['A'])for x in answers))
    save(label+'-answers',answers)
if __name__=="__main__":main()
