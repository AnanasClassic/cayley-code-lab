from pathlib import Path
import numpy as np
from panostats import load,weight,ci,sign,write,PRIMARY
def compare(label,times,first,other,omit=()):
    p,H,M,S,rows=load(label)
    T={(r['name'],r['seed'],r['method']):r for r in rows}
    keys=[h for h in sorted(H)if H[h]['family']not in omit]
    g=[H[h]['family']for h in keys]
    n=np.array([H[h]['n']for h in keys])
    Z=np.array([[[[weight(T[h,s,m],t)for t in times]for s in S]for h in keys]for m in(first,other)])
    assert np.max(np.diff(Z,axis=3))<=0 and Z[:,:,:,0].max()<max(n)+2
    A,B=Z.mean(axis=2)
    d=A-B;scaled=d*(100/n[:,None])
    Q=np.hstack([d,scaled,scaled-scaled[:,times.index(4),None]])
    v=Q.mean(axis=0);l,u=ci(Q,g,20000)
    err=Q-v
    # max studentised absolute deviations for a single family of time points.
    mid=scaled.mean(axis=0)
    import collections
    rng=np.random.default_rng(128887723)
    draw=np.zeros((20000,len(times)))
    for f in sorted(set(g)):
        ids=[j for j,x in enumerate(g)if x==f];L=len(ids)
        draw+=rng.multinomial(L,[1/L]*L,size=20000)@scaled[ids]
    draw/=len(g);sd=draw.std(axis=0)
    r=np.percentile(np.max(np.abs(draw-mid)/np.maximum(sd,1e-14),axis=1),95)
    out=[];unit=[]
    for i,t in enumerate(times):
        m=i+len(times);j=m+len(times)
        W=int((d[:,i]<0).sum());E=int((d[:,i]==0).sum());L=len(g)-E-W
        out.append(dict(first=first,other=other,H=len(g),starts=len(S),seconds=t,first_mean=A[:,i].mean(),other_mean=B[:,i].mean(),
                 raw=v[i],raw_lo=l[i],raw_hi=u[i],delta_pp=v[m],lo=l[m],hi=u[m],sim_lo=mid[i]-r*sd[i],sim_hi=mid[i]+r*sd[i],
                 wins=W,ties=E,losses=L,change=v[j],change_lo=l[j],change_hi=u[j],missing=int((Z[:,:,:,i]>n[None,:,None]).sum())))
        print(t,*[round(x,6)for x in (A[:,i].mean(),B[:,i].mean(),v[m],l[m],u[m],mid[i]-r*sd[i],mid[i]+r*sd[i],v[j],l[j],u[j])],W,E,L,out[-1]['missing'])
        for z,h in enumerate(keys):
            unit.append(dict(name=h,family=g[z],n=int(n[z]),seconds=t,first_mean=A[z,i],other_mean=B[z,i],delta_pp=scaled[z,i]))
    tag=label+('-trim' if omit else '')
    write(tag+'-curve',out);write(tag+'-curvematrix',unit)
if __name__=="__main__":
    for omit in ((),('direct-sum','mixed-rows')):
        compare('panolong',[.25,1,2,4,8,15,20,30],PRIMARY,'degree',omit)
