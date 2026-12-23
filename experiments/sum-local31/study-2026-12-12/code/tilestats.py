from tileplan import methods,label,design
from panostats import load,ci,write,weight
import json,numpy as np
from statistics import mean
from math import comb,log2
from neightune import check_counter,address
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];q,use,margin,mn,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];K=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    v,w,u,mm,cov,missing,fp,*bins=map(int,fetch('blocks'))
    assert (q,use,margin,mn)==(v,w,u,mm)
    levels=bins[:5];jumps=bins[5:]
    bases=ctr['bases'];assert sum(levels)==bases and mn*bases<=cov<=64*bases
    assert sum(levels[q+1:])==sum(jumps[q+1:])==0
    if not q:assert levels[0]==bases and cov==64*bases
    if use in(0,4):assert sum(jumps[1:])==0
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    P,*grades=map(int,fetch('grade'))
    assert P==pad==3 and sum(grades)==ctr['checks']-K*(K+1)//2==sum(jumps)
    for i in range(1,5):assert sum(grades[2+i:])<=sum(jumps[i:])
    first=int(q>=4);second=L+(q>=3)
    Q=comb(K-second,2);M=comb(L-first,2)
    assert L==min(K*s//100,256) and tau==t
    assert B==2**min(16,max(6,round(log2(comb(L,2)*a/100))))
    assert ctr['inserts']==M*bases and ctr['queries']==Q*bases and ctr['quick']==ctr['queries']*(1<<g)
    assert ctr['chosen']=='j'+m[1:]
    if use in(3,4):assert sum(jumps)==ctr['queries'] and 0<=missing<=sum(jumps)
    else:assert not missing
    bits,probes,*addr=map(int,fetch('addr'))
    assert B==1<<(bits+c)and probes==1<<(g-c)and addr==address(bits,probes,rule)
    events=[z for z in T if z[0]=='U'];assert len(events)==len(r['events'])
    nav=iter(z for z in T if z[:2]==['F','nav'])
    history=[]
    for z,(u,y,ids)in zip(events,r['events']):
        _,time,wt,d,bs,cc,*_=z;bb=int(bs);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=ctr['checks'] and bb<=ctr['bases']
        if bb:
            i,j,i0,j0,progress,ab,anti=map(int,next(nav)[2:])
            assert (i,j)==(bb,cc) and second<=j0<i0<K and 2<=int(d)-ab.bit_count()<=4
            assert 0<=ab<(1<<anti) and 0<=anti<=q
            idx=(bb-1)*Q+comb(i0-second,2)+j0-second+1
            assert progress==(1<<g)*idx
            if use>=3:assert cc==idx+K*(K+1)//2
        else:
            assert cc<=K*(K+1)//2
            progress=ab=0
        assert not history or history[-1][1]<cc and history[-1][2]<=progress
        history.append((bb,cc,progress,y,ids,ab))
    assert next(nav,None)==None
    z=dict(name=h,family=H[h]['family'],n=n,k=K,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=bases/r['wall'],calls=ctr['checks']/r['wall'],
           speed=ctr['quick']/r['wall'],M=M,Q=Q,B=B,
           scheme=q,use=use,margin=margin,minimum=mn,tau=t,observed=cov/bases,plain=levels[0]/bases,full=levels[q]/bases,
           extended=sum(jumps[1:])/max(1,sum(jumps)),elapsed=r['wall'],last=int(history[-1][-1]>0),
           missing=missing,fallback=missing/ctr['queries'],dim=mean([sum(i*x for i,x in enumerate(levels))/bases]),
           **{f'l{i}':v for i,v in enumerate(levels)},**{f't{i}':v for i,v in enumerate(jumps)},
           **{f'g{i+2}':v for i,v in enumerate(grades)})
    if steps>=1:
        u,q,w,t=fetch('goals');u=int(u);q=int(q);w=int(w)
        chunk=64*comb(K-K//2,2)
        assert float(t)==steps
        if use>=3:assert q==0 and w==K*(K+1)//2 and u==256
        else:assert q==200000000 and w==80000+K*(K+1)//2 and u==4*((q+chunk-1)//chunk)
        assert ctr['bases']>=u and ctr['quick']>=q and ctr['checks']>=w
        z.update(bases=min(y for i,j,x,y,*_ in history if i<=u),probes=min(y for i,j,x,y,*_ in history if x<=q),
                 checks=min(y for i,j,x,y,*_ in history if j<=w),s1=weight(r,1.),s01=weight(r,.1),
                 match=min(y for i,j,x,y,*_ in history if i<=256))
    return z,(bases,history)

def dev():
    l='tiledev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==34560
    rec=[data(H,x,p)[0]for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag.split('-')[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('scheme','use','margin','minimum','tau','observed','plain','full','dim','extended','last','speed','calls')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in dict.fromkeys(v.split('-')[0] for v in D):
        r=[x for x in out if x['kernel']==group]
        best=r[0];win[group]=best['method']
        print(group,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['speed']/1e6),'avg',round(mean(z['primary']for z in r),5))
        for t in (17,18,19):
            g=[v for v in r if v['tau']==t]
            print(group,t,*[round(mean(z[k]for z in g),4)for k in ('primary','wt','observed','full','dim','extended','last')])
    write(l+'-rank',out);Path('tables/tiledev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
