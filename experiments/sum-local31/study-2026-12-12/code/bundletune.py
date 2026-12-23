from bundleplan import *
from blendtune import grades
from panostats import load,ci,write,weight
from collections import Counter
import numpy as np
from statistics import mean
from math import comb
from functools import lru_cache
@lru_cache(None)
def classes(name):
    import coveraudit
    n,H,G,C=coveraudit.gen(Path("inputs",name+".txt").read_bytes());k=len(G)
    mult=Counter(C);zeros=mult.pop(0,0)
    return len(mult),sum(z>=2 for z in mult.values()),zeros
def proof(p,H,v,post=False):
    m=v['method'];s,b,pa,rule,g,c,t,fifo,keep,rho,split,steps=map(int,m[2:].split('-'));assert m[0]in'wz'
    ctr=v['counts'];T=ctr['record'];u='b-'+'-'.join(m.split('-')[3:])
    assert ctr['chosen']=='w'+m[1:]
    soft={**v,'method':u,'counts':{**ctr,'chosen':u}}
    A,B,C,q=grades(H,soft)
    cell=next(z[2:]for z in T if z[:2]==['F','label'])
    a,x,d,e,h,live,width,nfix,changes,proposed,extra,over=map(int,cell)
    name=v['name'];c1,c2,c3=classes(name);k=H[name]['k'];n=H[name]['n']
    assert (s,b)==(a,x)
    if s:
        assert (d,e,h,live)==(c1,c2,c3,c1-k)
        assert width==(n-k if s in (4,6)or live<64+int(next(r[6]for r in T if r[:2]==['F','m'])).bit_length()-1 else live)
        assert changes<=proposed and changes<=ctr['swaps'] and over<=extra
        if s in(1,6,7):assert not nfix
        else:assert nfix<=min(k-12,(min(k,e)*b+50)//100)
    else:assert (d,e,h,live,width,nfix,extra,over)==(0,0,0,n-k,n-k,0,0,0)
    Y=(ctr['bases']+63)//64
    r=dict(name=name,n=n,k=k,family=H[name]['family'],seed=v['seed'],method=m,scheme=s,parameter=b,classes=c1,heavy=c2,zeros=c3,live=live,
           width=width,nfix=nfix,duplicates=extra/Y if s else None,held=over/Y if s else None,speed=ctr['quick']/v['wall'],calls=ctr['checks']/v['wall'],
           bases_s=ctr['bases']/v['wall'],elapsed=v['wall'],wall=weight(v,p['seconds']),early=weight(v,p['seconds']/4))
    if not post:return r
    L=min(k*split//100,256);Q=comb(k-L,2);T0=k*(k+1)//2
    b0,fast,full=map(int,next(r[2:5]for r in T if r[:2]==['F','goals']))
    chunk=64*comb(k-k//2,2)
    assert fast==100000000 and full==25000+T0 and b0==4*((fast+chunk-1)//chunk)
    assert ctr['bases']>=b0 and ctr['quick']>=fast and ctr['checks']>=full
    history=[];updates=[z for z in T if z[0]=='U'];assert len(updates)==len(v['events'])
    tracker=iter(z for z in T if z[:2]==['F','nav'])
    for z,(u,y,ids)in zip(updates,v['events']):
        _,time,wt,d,base,cc,*_=z;bb=int(base);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=ctr['checks'] and bb<=ctr['bases']
        if not bb:
            assert cc<=T0;progress=0
        else:
            assert cc>T0
            raw=next(tracker);B,C,i,j,progress=map(int,raw[2:])
            assert (B,C)==(bb,cc) and L<=j<i<k
            assert progress==(1<<g)*((bb-1)*Q+comb(i-L,2)+j-L+1)
        assert not history or (history[-1][1]<cc and history[-1][2]<=progress)
        history.append((bb,cc,progress,y,ids))
    assert next(tracker,None)is None
    r.update(bases=min(w for i,j,z,w,_ in history if i<=b0),checks=min(w for i,j,z,w,_ in history if j<=full),
             probes=min(w for i,j,z,w,_ in history if z<=fast),s1=weight(v,1))
    return r,(ctr['bases'],history)
def dev():
    p,H,M,seeds,rows=load('bundledev');assert len(H)==65 and len(rows)==8840
    a=design();assert set(M)==set(a.values())
    stats=[proof(p,H,v)for v in rows];write('bundledev-runs',stats)
    out=[]
    for key,m in a.items():
        w=[v for v in stats if v['method']==m]
        rate=mean(v['wall']*100/v['n']for v in w)
        out.append(dict(tag=key,method=m,primary=rate,wt=mean(v['wall']for v in w),s1=mean(v['early']*100/v['n']for v in w),
                probes=mean(v['speed']/1e6 for v in w),bases=mean(v['bases_s']for v in w),calls=mean(v['calls']/1e6 for v in w),
                held=mean(v['held']or 0 for v in w),extra=mean(v['duplicates']or 0 for v in w)))
    out.sort(key=lambda r:r['primary']);write('bundledev-ranking',out)
    print("tag rate mean_w early Mprobes bases Mcalls heavy duplicates")
    for x in out:print(x['tag'],*(round(v,5)for v in list(x.values())[2:]))
    print('average over tables')
    for key in list(a.keys())[:17]:
        q=[x for x in out if x['tag'][1:]==key[1:]]
        assert len(q)==4
        print(key[1:],*(round(mean(z[j]for z in q),4)for j in ('primary','wt','s1','probes','bases','calls','held','extra')))
if __name__=='__main__':dev()
