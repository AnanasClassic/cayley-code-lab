"""Frozen contrasts in docs/DIVERSE.md. The paired unit is a parity-check matrix."""
import collections,json,hashlib
import numpy as np
from pathlib import Path
from divstats import load,weight,write
from pairpanel import analyze
from diverseplan import arms,subset
from diverse import LEGACY,ALL
EX={'direct-sum','mixed-rows','repeated','triples','varied','nested','grid'}
SEC=(.25,1,2,4)
def design():
    G={g:(lambda a,g=g:a['family']==g)for g in ALL}
    G.update(legacy=lambda a:a['family']in LEGACY,
             extra=lambda a:a['family']not in LEGACY,
             rest=lambda a:a['family']not in EX)
    plan=[('all','wall','part',m)for m in ('whole','regular','samewhole','prior','degree','rwAuto')]
    plan += [('extra','wall','part',m)for m in ('regular','prior')]+[('rest','wall','part','regular')]
    return G,plan
def extract(H,A,R):
    vmap={m:next(k for k in A if A[k]==m)for m in A.values()};rows=[];T={}
    for v in R:
        h=v['name'];s=v['seed'];m=v['method'];a=H[h];e=v['events'];x=v['counts']
        assert m in vmap
        row=dict(name=h,seed=s,tag=vmap[m],family=a['family'],n=a['n'],k=a['k'],job=v['job'],cpu=v['cpu'],
          elapsed=v['wall'],first=e[0][0],last=max([t for t,w,u in e if t<=4]+[-1]),words=len(e),target=a['target'],
          **{k:x.get(k)for k in ('bases','checks','quick','queries','trials')},
          **{('t'+str(t)if t!=4 else 'wall'):weight(v,t)for t in SEC})
        if a['target']!=None:assert a['family']in ('graphic','product') and min(w for t,w,b in e)>=a['target']
        T[h,s,m]=row;rows.append(row)
    assert len(T)==len(rows)
    return T,rows
def supplementary(H,A,T,S):
    names=sorted(H)
    g=np.array([H[h]['family']for h in names]);n=np.array([H[h]['n']for h in names])
    targets=np.array([(H[h]['target'] or -1)for h in names])
    first=list(dict.fromkeys(A.values()));order=[next(k for k in A if A[k]==m)for m in first]
    perf=[];drop=[];scores=[]
    for t in SEC:
        metric='wall'if t==4 else 't'+str(t)
        X=np.array([[[T[h,s,m][metric]for s in S]for h in names]for m in first])
        U=X.mean(axis=2)
        assert U.shape==(22,576)
        minimum=U.min(axis=0)
        low=X.min(axis=(0,2));winners=(U==minimum).sum(axis=0)
        for i,k in enumerate(order):
            v=U[i];b=X[i]
            scores.append(dict(t=t,tag=k,mean=v.mean(),pp=(100*v/n).mean(),missing=(b>n[:,None]).sum(),
                 best_at_three=b.min(axis=1).mean(),joint_best=(v==minimum).sum(),sole_best=((v==minimum)&(winners==1)).sum(),
                 hit_any=(b.min(axis=1)==low).sum(),excess= (100*(v-minimum)/n).mean()))
            if t!=4:continue
            for f in ALL:
                keep=g!=f;assert keep.sum()==558
                z=U[order.index('part'),keep]-v[keep]
                drop.append(dict(removed=f,other=k,delta_pp=(100*z/n[keep]).mean(),diff=z.mean(),
                        wins=(z<0).sum(),ties=(z==0).sum(),losses=(z>0).sum()))
            for f in ('product','graphic'):
                sel=g==f;delta=b[sel]-targets[sel,None];assert np.min(targets[sel])>0 and np.min(delta)>=0
                perf.append(dict(family=f,tag=k,matrices=int(sel.sum()),runs=delta.size,
                             exact=int((delta==0).sum()),any_of_three=int((delta.min(axis=1)==0).sum()),excess=delta.mean()))
    return scores,drop,perf
def main():
    p,H,M,S,R=load("diverse");A=arms()
    assert len(H)==576 and len(M)==22 and len(S)==3 and len(R)==38016 and p["seconds"]==4.
    assert sorted(set(A.values()))==M and A['tiles']==A['part'] and A['whole']==A['samewhole']
    assert set(ALL)=={u['family']for u in H.values()}
    assert set(collections.Counter(v['family']for v in H.values()).values())=={18}
    assert not {x["rref_sha256"]for x in json.load(open("divfit.json"))}&{x["rref_sha256"]for x in H.values()}
    ss=subset()
    assert hashlib.sha256(" ".join(ss).encode()).hexdigest()=="4848eaa4371c537cca264a9862595e24f727e8ff46d17017169c9edcd6418219"
    assert set(ss)=={v["id"]for v in json.load(open("divlong.json"))}
    T,rows=extract(H,A,R);write("diverse-runs",rows)
    scores,drop,perf=supplementary(H,A,T,S)
    write("diverse-robustness",drop);write("diverse-ranking",scores);write("diverse-exact",perf)
    G,requests=design()
    pairs=[('part',m)for m in A if m not in ('part','tiles')]
    pairs += [('MLP','SUM'),('lookahead','MLP'),('lookahead','RL'),('prior','degree'),('regular','prior'),('regular','degree'),('whole','regular'),('neutral','leaf')]
    res=analyze('diverse',H,S,T,A,[],pairs,('wall',),primary_groups=('all','extra','rest'),groups=G,requests=requests,resources=())
    assert len(res)==9 and all(r['H']==dict(all=576,extra=288,rest=450)[r['group']]for r in res)
    for k in ['regular','whole','prior','degree','rwAuto']:
        y=[v for v in drop if v['other']==k]
        print('LOFO',k,*[(v['removed'],round(v['delta_pp'],6))for v in(min(y,key=lambda x:x['delta_pp']),max(y,key=lambda x:x['delta_pp']))])
if __name__=="__main__":main()
