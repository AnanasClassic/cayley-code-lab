from qecmethods import *
import os,time,json
def check(path,seq=71):
    import qdist
    r=matrix(path);r0=now()
    q=loadq()
    for m in ['QDistEvol','QDistRndMW']:
        f=q.codeDistance(r,method=m,params=param(m,300),seed=seq)
        qdist.equivalence(path)
        v=qdist.ORIGINAL(r,None,params=qdist.parameters(m,300),seed=seq)
        assert v[0]==f['d']and np.array_equal(v[1],f['L']),(m,v[0],f['d'])
    qtm=now()-r0;r0=now()
    log=[bp(path,seq,trials=8) for _ in range(2)]
    assert [t[1:]for t in log[0][0]]==[t[1:]for t in log[1][0]]
    btm=now()-r0;r0=now()
    u,c,w=side(path,seq,trials=900)
    u0,c0,w0=side(path,seq,trials=900,raw=True)
    assert u[-1][1]==u0[-1][1] and c['trials']==c0['trials']
    stm=now()-r0
    return dict(q=qtm,bp=btm,side=stm,numpy=version("numpy"),numba=version("numba"),scipy=version("scipy"),ldpc=version("ldpc"),stim=version('stim'))
if __name__=="__main__":
    path=Path("inputs/H-102.txt");tm=now()
    print('warm',os.getenv('SLURM_PROCID','local'),check(path),now()-tm,flush=True)
    if "full" in sys.argv:
        for i in ("H-102","AJ_95"):
            p=path.with_name(i+".txt");h=matrix(p)
            import qdist
            for m in ('QDistRndMW','QDistEvol','Sisyphus','BP'):
                # fixed count for the decoder so even the most expensive H can be checked
                if m=='Sisyphus':e,c,t=side(p,71,3.,trials=5000000)
                elif m=='BP':e,c,t=bp(p,71,trials=9)
                else:e,c,t=qdist.run(p,m,71,3.)
                assert e and all(t0<=t+1e-5 and len(set(a))==w and not np.any(h[:,np.array(a)-1].sum(axis=1)%2) for t0,w,a in e)
                print('pass',i,m,len(e),round(t,4),c['trials'],e[-1][1],flush=True)
