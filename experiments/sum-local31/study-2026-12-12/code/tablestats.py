from tableplan import arms,choose,DENSE
from panostats import load,ci,write,weight,sign
from blendholdstats import measurements
from statistics import mean
import numpy as np
from collections import defaultdict
import braidstats,duostats,aidstats,mirrorstats
label='tablehold'
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*900 and len(H)==300 and len(S)==3 and set(M)==set(A.values())
    assert set(v['family']for v in H.values())==set(DENSE) and p['seconds']==4
    by={};hist={};records=defaultdict(list)
    for r in rows:
        h,s,m=r['name'],r['seed'],r['method'];tag=m[0]
        if tag=='b':v,trace=measurements(p,H,r)
        else:
            d=dict(v=braidstats,j=duostats,a=aidstats,z=mirrorstats,y=mirrorstats)[tag]
            v,trace=d.data(H,r,p)
            if tag in 'zy':v.update(quick_s=v['speed'],checks_s=v['calls'])
        by[h,s,m]=v
        # Compare (basis, full check, probe, weight, support), including
        # all improvements, beyond just the best at a particular budget.
        hist[h,s,m]=trace[0],[t[:5]for t in trace[1]]
        records['y'if tag=='z'else tag].append(v)
    print("counts",[(k,len(v))for k,v in records.items()],flush=True)
    for k,t in records.items():write(label+'-'+k+'-runs',t)
    eq=defaultdict(int)
    for h in H:
        for t in S:
            f=lambda a:by[h,t,A[a]]
            def same(a,b):
                u,x=hist[h,t,A[a]];v,y=hist[h,t,A[b]]
                end=min(u,v)
                assert [z for z in x if z[0]<=end]==[z for z in y if z[0]<=end],(h,t,a,b)
                eq[a]+=1
            for key in ('paid','single','double','matched'):
                same(key,'scalar-'+key)
            same('matched','matched-native')
            same('copy','one-table')
            same('static','noguide')
            for k in ('single','double','fresh','ref-D-plus'):
                for j in ('bases','probes'):
                    assert f(k)[j]<=f('ref-D-low' if k=='ref-D-plus'else k+'-low')[j]
            for k in ('single','double'):same(k+'-uniform',k+'-blend')
            same('ref-D-uniform','ref-D')
            for a,b in [('bridge','stars'),('guided','noguide'),('parity','copy'),('parity','apart')]:
                for j in ('Q','M','B'):assert f(a)[j]==f(b)[j],(h,a,b,j)
    print('common histories',dict(eq),flush=True)
    return H,S,by
def analyze(H,S,T):
    A=arms();print('winners',choose())
    names=sorted(H);fam=np.array([H[h]['family']for h in names]);groups=['all',*DENSE]
    n=np.array([H[h]['n']for h in names])
    key='single'if A['single']==A['paid']else'double'
    controls=[('single','single-low','probes'),('double','double-low','probes'),('paid',key+'-low','checks'),
           ('paid','matched-native','wall'),('paid','ref-D','wall'),('matched-plus','matched','wall'),('ref-D-plus','ref-D','wall'),
           ('parity','copy','probes'),('parity','apart','probes'),('bridge','stars','probes'),('guided','noguide','probes')]
    pairs=[u[:2]for u in controls]+[('paid','matched'),('paid',key+'-uniform'),('paid',key+'-blend'),
              ('single','double'),('paid','ref-B'),('paid','ref-V'),('paid','ref-G'),('fresh','fresh-low'),('paid','fresh'),
              ('ref-D-plus','ref-D-uniform'),('ref-D-plus','ref-D-low'),('paid','alt-margin'),('paid','ref-D-plus'),
              ('parity','one-bit'),('parity','one-table'),('parity','contiguous'),('parity','independent'),('parity','same'),
              ('bridge','plain-edges'),('bridge','separate'),('bridge','ref-D'),('guided','static'),('guided','anti'),
              ('guided','dynamic'),('guided','ref-D'),('scalar-paid','scalar-matched'),('scalar-single','scalar-double')]
    summary=[];primary=[];unit=[];totals=[];budget=[]
    for metric in ('wall','probes','bases','checks','s1','s01','quick_s','checks_s','bases_s'):
        M={tag:np.array([[T[h,s,m][metric]for s in S]for h in names])for tag,m in A.items()}
        if metric in ('quick_s','checks_s','bases_s'):
            X=np.array([(np.log(M[a]/M[b])).mean(axis=1)for a,b in pairs]).T
            lo,hi=np.exp(ci(X,fam,20000))
            for j,(a,b)in enumerate(pairs):
                budget.append(dict(metric=metric,first=a,other=b,gm=np.exp(X[:,j].mean()),lo=lo[j],hi=hi[j],
                                      a_median=np.median(M[a]),b_median=np.median(M[b])))
            continue
        v={k:t.mean(axis=1)for k,t in M.items()}
        for i,h in enumerate(names):
            unit.append(dict(metric=metric,name=h,family=fam[i],n=n[i],k=H[h]['k'],**{a:q[i]for a,q in v.items()}))
        W=np.stack([(M[a]-M[b]).mean(axis=1)for a,b in pairs],axis=1)
        for group in groups:
            sel=np.ones(len(names),bool)if group=='all'else fam==group
            for name,vec in v.items():
                a=vec[sel];totals.append(dict(metric=metric,group=group,tag=name,method=A[name],H=len(a),
                  pp=(100*a/n[sel]).mean(),weight=a.mean(),best3=M[name][sel].min(axis=1).mean()))
            d=100*W[sel]/n[sel,None];lo,hi=ci(np.hstack([d,W[sel]]),fam[sel],20000 if group=='all'else 4000)
            for i,(a,b)in enumerate(pairs):
                x=d[:,i];j=i+len(pairs)
                rec=dict(group=group,H=len(x),metric=metric,first=a,other=b,delta_pp=x.mean(),lo=lo[i],hi=hi[i],
                         mean_w=v[a][sel].mean(),other_w=v[b][sel].mean(),diff=W[sel,i].mean(),lo_raw=lo[j],hi_raw=hi[j],
                         wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
                if group=='all'and i<len(controls)and metric==controls[i][2]:
                    rec['p_sign']=sign(x);primary.append(rec)
                summary.append(rec)
    assert len(primary)==len(controls)
    mx=0.
    for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(len(primary)-j)*r['p_sign']));r['p_holm']=mx
    for q in primary:print('confirm',q['metric'],q['first'],q['other'],*[round(q[k],6)for k in ('delta_pp','lo','hi','mean_w','other_w','diff','wins','ties','losses','p_holm')])
    for q in sorted(totals,key=lambda v:v['pp']):
        if q['group']=='all'and q['metric']=='wall':
            print('wall',q['tag'],round(q['weight'],4),round(q['pp'],5))
    write(label+'-primary',primary);write(label+'-matrix',unit);write(label+'-contrasts',summary);write(label+'-totals',totals);write(label+'-throughput',budget)
if __name__=='__main__':analyze(*audit())
