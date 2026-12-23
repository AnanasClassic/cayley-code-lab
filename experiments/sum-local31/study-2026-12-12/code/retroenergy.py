"""Secondary analysis after the fixed-basis comparison. Retrospective within-pair cutoffs."""
import numpy as np
from panostats import load,ci,write
def run(label='energetic'):
    p,H,ms,seeds,rows=load(label);names=sorted(H);data={}
    selected=['e-log','e-rich','e-corr','e-fixed']
    for a in rows:
        h=a['name'];s=a['seed'];m=a['method'];k=H[h]['k'];n0=k*(k+1)//2
        if m not in selected:continue
        w=[(int(u[5])-n0,int(u[2])) for u in a['counts']['record'] if u[0]=='U']
        c=next(int(u[-3])-n0 for u in a['counts']['record']if u[:2]==['F','fixed'])
        assert c>=300000 and all(x[0]<y[0] for x,y in zip(w,w[1:]))
        data[h,s,m]=(w,c)
    out=[];det=[]
    for name in ['300k','min','initial']:
        X=[]
        for h in names:
            z=[]
            for s in seeds:
                n=300000 if name=='300k' else min(data[h,s,m][1]for m in selected)if name=='min'else 0
                d={m:min(w for i,w in data[h,s,m][0]if i<=n)for m in selected}
                det.append(dict(group=name,name=h,seed=s,exact4=n,**d))
                z.append([d[m]for m in selected])
            X.append(np.mean(z,axis=0))
        X=np.array(X);F=[(H[h]['family'],H[h]['J'],H[h]['L'],H[h]['z'])for h in names]
        if name=='initial':assert np.allclose(X,X[:,:1])
        for tag,sel in [('all',list(range(len(X)))),('J3',[i for i,h in enumerate(names)if H[h]['J']==3]),('J4+',[i for i,h in enumerate(names)if H[h]['J']>3])]:
            d=X[sel,0:1]-X[sel]
            lo,hi=ci(d,[F[i]for i in sel],20000)
            for j,m in enumerate(selected[1:],1):
                x=d[:,j]
                r=dict(group=tag,criterion=name,m=m,H=len(sel),log=X[sel,0].mean(),other=X[sel,j].mean(),diff=x.mean(),lo=lo[j],hi=hi[j],w=int(sum(x<0)),t=int(sum(x==0)),l=int(sum(x>0)))
                out.append(r)
                if j==1:print(tag,name,m,*[round(a,3)if type(a)!=str else a for a in list(r.values())[3:]])
    write(label+'-equalchecks',out);write(label+'-equalchecks-raw',det)
if __name__=='__main__':run()
