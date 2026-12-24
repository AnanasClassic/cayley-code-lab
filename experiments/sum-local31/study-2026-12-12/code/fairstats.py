"""Independent timing, work and equal tuning contrasts."""
from fairplan import *
from panostats import load,ci,sign,write,weight
from itertools import product
from collections import defaultdict
from statistics import mean,median
import numpy as np
def analyze(label='fair'):
    p,H,ms,seeds,rows=load(label);cap=p['seconds'];idx={};costs=[];traces={};checks=0
    picks=choices();D=picks['D'];Q=picks['Q']
    base=[S0,SP,SF,LF,L0,D,Q,*swapped()];matches=set(base+[z(m)for m in base]+knobs())
    assert set(ms)==matches|{SD,L}
    groups=defaultdict(list)
    names=sorted(H)
    for h in names:
        groups['all'].append(h);groups[H[h]['family']].append(h)
        if h!='fair00000':groups['without-smoke'].append(h)
    for r in rows:
        h=r['name'];s=r['seed'];m=r['method'];k=H[h]['k'];c=r['counts'];rec=c['record'];u=[a for a in rec if a[0]=='U']
        assert len(u)==len(r['events'])
        last=0;current=[]
        for d,e in zip(u,r['events']):
            assert float(d[1])==e[0]and int(d[2])==e[1]
            b=int(d[4]);cc=int(d[5]);assert last<cc<=c['checks']and b<=c['bases'];last=cc
            current.append((b,cc,e[1],tuple(e[2])))
        traces[h,s,m]=(c['bases'],current)
        rate={x:c[x]/r['wall'] for x in ('bases','checks','quick')}
        extra=dict(name=h,family=H[h]['family'],n=H[h]['n'],k=k,seed=s,method=m,job=r['job'],cpu=r['cpu'],time=r['wall'],**rate)
        v=dict(wall=weight(r,cap),s1=weight(r,1.),early=weight(r,.1))
        if m in matches:
            x=next(d for d in rec if d[:2]==['F','goals'])
            b,q,f=map(int,x[2:5]);assert float(x[5])==cap
            count=((k+1)//2)*(((k+1)//2)-1)//2;g=1<<int(m.split('-')[1]);segment=g*count
            assert c['quick']==segment*c['bases']
            assert q==((400000000+64*count-1)//(64*count))*(64*count)
            assert b==q//(16*count)and f==k*(k+1)//2+200000
            assert c['bases']>=b and c['quick']>=q and c['checks']>=f
            assert q%segment==0
            v.update(bases=min(w for j,l,w,_ in current if j<=b),probes=min(w for j,l,w,_ in current if j<=q//segment),
                     checks=min(w for j,l,w,_ in current if l<=f))
            extra.update(base_goal=b,quick_goal=q,word_goal=f)
        for metric,y in v.items():idx[h,s,m,metric]=y
        costs.append({**extra,**{'w_'+k:y for k,y in v.items()}})
    for h in names:
        for s in seeds:
            for left,right in [(S0,SP),(SP,SF),(L0,LF),(S0,SD),(L0,L)]+[(m,z(m))for m in dict.fromkeys(base)]:
                b1,u1=traces[h,s,left];b2,u2=traces[h,s,right]
                end=min(b1,b2)-1
                assert [x for x in u1 if x[0]<=end]==[x for x in u2 if x[0]<=end],(h,s,left,right)
                checks+=1
    write(label+'-runs',costs)
    print('identical common histories',checks,'late trial tails',sum(u['time']>cap+.03 for u in costs),'max return',max(u['time']for u in costs))
    pairs=[('tuned',Q,D),('scalar-tuned',z(Q),z(D)),('historical',L,SD),('buffer-S',SP,S0),('buffer-L',L0,LF),
           ('layout-S',SF,SP),('native',L0,SP),('flat',L0,SF),('slow',LF,S0),('scalar',z(L0),z(SP)),
           ('scalar-flat',z(L0),z(SF)),('scalar-slow',z(LF),z(S0)),('vector-S',SP,z(SP)),('vector-L',L0,z(L0)),
           ('tuned-D',D,SP),('tuned-Q',Q,L0),('tuned-D-v-original-L',D,L0),('common-v-old-S',SP,SD),('common-v-old-L',L0,L)]
    dt,qt=swapped()
    pairs.extend([('matched18',Q,dt),('matched20',qt,D),('scalar18',z(Q),z(dt)),('scalar20',z(qt),z(D)),
                  ('thresholdQ',Q,qt),('thresholdD',dt,D)])
    compare=[];matrix=[];summaries=[];effects=[]
    for metric in ('wall','probes','bases','checks','s1','early'):
        arms=ms if metric in ('wall','s1','early')else sorted(matches)
        ids={m:i for i,m in enumerate(arms)}
        mat=np.array([[[idx[h,s,m,metric]for s in seeds]for m in arms]for h in names])
        A=mat.mean(axis=2);n=np.array([H[h]['n']for h in names]);P=100*A/n[:,None]
        for i,h in enumerate(names):matrix.append(dict(name=h,family=H[h]['family'],n=n[i],k=H[h]['k'],metric=metric,**dict(zip(arms,A[i]))))
        for m in arms:
            i=ids[m];c=[r for r in costs if r['method']==m]
            summaries.append(dict(metric=metric,method=m,pp=P[:,i].mean(),w=A[:,i].mean(),best3=mat[:,i].min(axis=1).mean(),
                 median_bases_s=median(v['bases']for v in c),median_quick_s=median(v['quick']for v in c),
                 median_checks_s=median(v['checks']for v in c),mean_return=mean(v['time']for v in c)))
        contrasts=[(name,a,b)for name,a,b in pairs if a in ids and b in ids]
        W=np.array([(mat[:,ids[a],:]-mat[:,ids[b],:]).mean(axis=1) for _,a,b in contrasts]).T
        gains=100*W/n[:,None]
        X=np.stack([P[:,ids[m]] for m in knobs()],axis=1).reshape((len(names),2,2,2,2))
        main=[]
        for i,k in enumerate(['G','bits','fifo','keep'],1):
            vec=(np.take(X,1,axis=i)-np.take(X,0,axis=i)).reshape((len(names),-1)).mean(axis=1)
            main.append((k,vec))
        for i,k in enumerate(['G','bits','fifo','keep'],1):
            for j,y in enumerate(['G','bits','fifo','keep'],1):
                if i>=j:continue
                sub=np.diff(np.diff(X,axis=j),axis=i)
                main.append((k+'*'+y,sub.reshape((len(names),-1)).mean(axis=1)))
        main.append(('joint',X[:,1,1,1,1]-X[:,0,0,0,0]))
        V=np.column_stack([g for k,g in main])
        for g,hs in groups.items():
            if g!='all'and metric in('s1','early'):continue
            ix=[names.index(h)for h in hs];F=[H[h]['family'] for h in hs];reps=20000 if g=='all'else 4000
            lo,hi=ci(gains[ix],F,reps);l2,h2=ci(V[ix],F,reps)
            for i,(name,a,b)in enumerate(contrasts):
                delta=gains[ix,i];J=W[ix,i]
                row=dict(group=g,metric=metric,contrast=name,first=a,other=b,H=len(ix),mean_pp=P[ix,ids[a]].mean(),
                         base_pp=P[ix,ids[b]].mean(),delta_pp=delta.mean(),lo=lo[i],hi=hi[i],mean_w=A[ix,ids[a]].mean(),
                         other_w=A[ix,ids[b]].mean(),diff=J.mean(),wins=int(sum(J<0)),ties=int(sum(J==0)),losses=int(sum(J>0)))
                if g=='all'and metric=='wall'and name=='tuned':row['p_sign']=sign(delta)
                compare.append(row)
                if g=='all'and (metric=='wall'or metric in('probes','checks','bases')and name in ('native','tuned','flat','scalar-tuned')):
                    print(metric,name,*(round(e,6)for e in(delta.mean(),lo[i],hi[i])),row['wins'],row['ties'],row['losses'])
            for i,(key,_)in enumerate(main):
                delta=V[ix,i];effects.append(dict(group=g,metric=metric,factor=key,H=len(ix),delta_pp=delta.mean(),lo=l2[i],hi=h2[i]))
                if g=='all'and metric in ('wall','probes')and '*'not in key:print(metric,key,*(round(e,6)for e in(delta.mean(),l2[i],h2[i])))
    write(label+'-matrix',matrix);write(label+'-contrasts',compare);write(label+'-totals',summaries);write(label+'-factorial',effects)
    throughput=[];cost={(d['name'],d['seed'],d['method']):d for d in costs}
    for name,a,b in pairs:
        x=[]
        for h in names:
            y=[[np.log(cost[h,s,a][k]/cost[h,s,b][k]) for k in ('bases','quick','checks')]for s in seeds]
            x.append(np.mean(y,axis=0))
        x=np.array(x);lo,hi=np.exp(ci(x,[H[h]['family']for h in names],20000))
        for i,z0 in enumerate(('bases','quick','checks')):
            throughput.append(dict(contrast=name,first=a,other=b,resource=z0,gm=np.exp(x[:,i].mean()),lo=lo[i],hi=hi[i]))
    write(label+'-throughput',throughput)
if __name__=='__main__':analyze()
