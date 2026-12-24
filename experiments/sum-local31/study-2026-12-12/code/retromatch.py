"""Conditional audit of trajectories already in the frozen study. No simulated search."""
import json,gzip,statistics,sys
from pathlib import Path
import numpy as np
from pano_plan import PRIMARY,SD,L,u
from panostats import ci
from analysis import write
from stats import verify,META
DENSE={'dense','bernoulli','planted','even','self-dual','circulant','qc-dense','BCH-short','RM-punctured','repeated'}
def main(label):
    root=Path('results',label);p=json.loads((root/'plan.json').read_bytes())
    META.update({o['id']:o for o in json.loads(Path(label+'.json').read_bytes())})
    rows=[];validate=0;replay={};details=[]
    for j,(name,s,order) in enumerate(p['groups']):
        meta=META[name];family=meta['family'];n=meta['n'];k=meta['k']
        if family not in DENSE:continue
        obj=json.loads(gzip.decompress((root/f'{j:05d}.json.gz').read_bytes()))
        assert obj['name']==name and obj['seed']==s and len(obj['cpu'])==1
        data={d['method']:d for d in obj['rows']}
        m0=u(s=5,a=1,struct=0)
        arms=[L,SD,PRIMARY,m0,'degree']
        bits={}
        for im,m in enumerate(arms):
            o=data[m];c=o['counts'];es=o['events']
            verify(name,es);validate+=len(es)
            sub=[d for d in c['record'] if d[0]=='U']
            f=[d for d in c['record'] if d[0]=='F'and d[1]=='u']
            if m=='degree' and c['chosen']!=SD:continue
            if m in (m0,PRIMARY)and(len(f)!=1 or f[0][2]=='1'):continue
            assert len(es)==len(sub)
            G=16 if im in (0,2,3) else 8
            if c['queries']!=c['bases']*((k+1)//2)*(((k+1)//2)-1)//2 or c['quick']!=c['queries']*G:
                raise ValueError((name,m,k,c['queries'],c['quick']))
            rec=[]
            for e,v in zip(es,sub):
                assert int(v[2])==e[1] and float(v[1])==e[0]
                rec.append((int(v[4]),int(v[5]),int(v[2]),tuple(e[2])))
            bits[m]=(c,rec)
        for same,ref in [(m0,L),(PRIMARY,L),('degree',SD)]:
            if same not in bits:continue
            b=min(bits[same][0]['bases'],bits[ref][0]['bases'])-1
            assert [t for t in bits[same][1]if t[0]<=b]==[t for t in bits[ref][1]if t[0]<=b],(same,ref,name,s)
            replay[same]=replay.get(same,0)+1
        c1,z1=bits[L];c0,z0=bits[SD];b1=c1['bases']-1;b0=c0['bases']-1
        assert min(b1,b0)>10
        b=min(b0,b1);q=min(b0//2,b1);cc=int(.95*min(c0['checks'],c1['checks']))
        def wt(z,b,c=10**18):return min(w for a,x,w,_ in z if a<=b and x<=c)
        observs={'wall':(z1[-1][2],z0[-1][2]),'bases':(wt(z1,b),wt(z0,b)),
                 'probes':(wt(z1,q),wt(z0,2*q)),'checks95':(wt(z1,b1+1,cc),wt(z0,b0+1,cc))}
        for metric,(v,w) in observs.items():
            details.append(dict(name=name,family=family,n=n,k=k,seed=s,metric=metric,L=v,SD=w,
                 delta_pp=100*(v-w)/n,ratio_bases=b1/b0,ratio_probes=c1['quick']/c0['quick'],
                 ratio_checks=c1['checks']/c0['checks'],common_bases=b,common_probes=q*16*((k+1)//2)*(((k+1)//2)-1)//2,common_checks=cc,
                 L_bases=b1+1,SD_bases=b0+1,L_checks=c1['checks'],SD_checks=c0['checks']))
    write(label+'-retro',details)
    print(label,'verified witnesses',validate,'identical common histories',replay)
    for metric in ('wall','bases','probes','checks95'):
        sel=[d for d in details if d['metric']==metric];by={}
        for d in sel:by.setdefault(d['name'],[]).append(d)
        X=np.array([np.mean([[v[z] for z in ('delta_pp','L','SD','ratio_bases','ratio_probes','ratio_checks')]for v in arr],axis=0)for arr in by.values()])
        F=np.array([arr[0]['family']for arr in by.values()])
        lo,hi=ci(X,F,20000);v=X[:,0]
        print(metric,len(X),X.mean(axis=0).round(6),lo[0].round(6),hi[0].round(6),int(sum(v<-1e-8)),int(sum(abs(v)<1e-8)),int(sum(v>1e-8)))
        for fam in ['all']+sorted(set(F)):
            mask=np.ones(len(v),dtype=bool)if fam=='all'else F==fam
            lb,ub=ci(X[mask],F[mask],20000 if fam=='all'else 2000)
            t=v[mask]
            rows.append(dict(metric=metric,family=fam,H=len(t),delta_pp=t.mean(),lo=lb[0],hi=ub[0],wins=int(sum(t<-1e-8)),ties=int(sum(abs(t)<1e-8)),losses=int(sum(t>1e-8)),**dict(zip(['L','SD','ratio_bases','ratio_probes','ratio_checks'],X[mask].mean(axis=0)[1:]))))
    write(label+'-retro-summary',rows)
if __name__=='__main__':main(*sys.argv[1:])
