from blendplan import *
from panostats import load,ci,write,weight
from neightune import check_counter
import numpy as np
from statistics import mean
def grades(H,r):
    m=r['method'];assert m[1]=='-' and m[0]in 'bz'
    q,pad,rule,g,c,t,fifo,keep,a,s,x=map(int,[0,*m[2:].split('-')])
    h=r['name'];k=H[h]['k'];ctr=r['counts']
    check_counter(H,{**r,'method':'a'+m[3:]})
    assert ctr['chosen']=='b'+m[1:]
    P,A,B,C=map(int,next(v[2:]for v in ctr['record']if v[:2]==['F','grade']))
    assert P==pad and A+B+C==ctr['checks']-k*(k+1)//2
    assert (pad==3 or A==0)and (pad or B==0)
    ev=[z for z in ctr['record'] if z[0]=='U'];assert len(ev)==len(r['events'])
    assert all(int(z[3])in ((2,3,4) if pad==3 else (3,4)if pad else (4,))for z in ev if int(z[4])>0)
    return A,B,C,int(ev[-1][3])if int(ev[-1][4])else 0
def analyze():
    label='blenddev';p,H,ms,seeds,rows=load(label)
    grid0=grid();assert len(rows)==34560 and len(H)==60 and len(seeds)==2 and set(ms)==set(sum(grid0.values(),[]))
    index={}
    for r in rows:
        a,b,c,t=grades(H,r);size=max(1,a+b+c)
        r.update(a2=a/size,a3=b/size,a4=c/size,t=t)
        index[r['name'],r['seed'],r['method']]=r
    H0=sorted(H);fam=[H[h]['family']for h in H0];n=np.array([H[h]['n']for h in H0])
    picks={};out=[];tab={}
    for cls,methods in grid0.items():
        rank=[]
        for m in methods:
            pad,rule,g,l,t,q,v,a,s,x=map(int,m[2:].split('-'))
            tr=[[index[h,seed,m]for seed in seeds]for h in H0]
            rr=sum(tr,[])
            def values(func):return np.array([mean(func(r)for r in seq)for seq in tr],float)
            w=values(lambda r:weight(r,.65));early=values(lambda r:weight(r,.30));speed=values(lambda r:r['counts']['quick']/r['wall'])
            bs=values(lambda r:r['counts']['bases'])
            pp=100*w/n;tab[m]=pp,speed
            rec=dict(mode=cls,method=m,primary=np.mean(pp),secondary=np.mean(100*early/n),wt=np.mean(w),
                     quick_s=np.mean(speed),bases=np.mean(bs),lanes=1<<g,per_slot=1<<l,threshold=t,ratio=a,split=s,steps=x,
                     a2=mean(r['a2']for r in rr),a3=mean(r['a3']for r in rr),t2=sum(r['t']==2 for r in rr),t3=sum(r['t']==3 for r in rr))
            rank.append((rec['primary'],rec['secondary'],m,rec))
        rank.sort();picks[cls]=rank[0][2]
        for j,(_,_,m,z)in enumerate(rank):
            out.append(dict(rank=j+1,**z))
            if j<4:print(cls,j+1,m,round(z['primary'],5),round(z['secondary'],5),round(z['quick_s']/1e6),z['t2'],z['t3'])
    mid=[]
    for cls in ('ball','direct','all'):
        v=sum([grid0[s+'3']for s in ('ball','direct') if cls in ('all',s)],[])
        d0=[];d1=[]
        for m in v:
            c='b-0-'+m[4:]
            x,q=tab[m];y,u=tab[c]
            d0.append(x-y);d1.append(np.log(q/u))
        X=np.array([np.mean(d0,axis=0),np.mean(d1,axis=0)]).T
        l,h=ci(X,fam,20000)
        mid.append(dict(group=cls,knobs=len(v),H=len(H0),delta=X[:,0].mean(),lo=l[0],hi=h[0],
                        speed=np.exp(X[:,1].mean()),speed_lo=np.exp(l[1]),speed_hi=np.exp(h[1])))
        print(cls,*(round(mid[-1][k],5) for k in ('delta','lo','hi','speed')))
    write(label+'-picks',out);write(label+'-group',mid)
    dest=Path('tables/'+label+'-winners.json');s=json.dumps(picks,indent=2)+'\n'
    if dest.exists():assert s==dest.read_text()
    dest.write_text(s)
if __name__=='__main__':analyze()
