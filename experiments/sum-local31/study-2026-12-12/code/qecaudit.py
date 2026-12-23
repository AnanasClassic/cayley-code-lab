"""Repeat the fixed trial counts of the historical GitHub panel. No timing claims."""
import zipfile,json,collections,random,sys,hashlib,time,platform,os,io,contextlib
from pathlib import Path
import qecmethods as qm
import numpy as np
from ghaudit import sha,mat,witness,write
from importlib.metadata import version
z=zipfile.ZipFile("ghcheck/benchmarks.zip")
entries=json.loads(z.read('benchmarks.json'));by={e['id']:e for e in entries}
assert len(by)==len(entries)==171
def ready():
    folder=Path("ghcheck/H");folder.mkdir(exist_ok=True,parents=True)
    for r in entries:
        x=r['id'];p=folder/(x+'.txt')
        raw=z.read('H/'+x+'.txt');assert sha(raw)==r['H_sha256']
        if not p.exists():p.write_bytes(raw)
        assert p.read_bytes()==raw
def inputs(i):
    p=Path("ghcheck/H")/(i+".txt");r=by[i];s=p.read_bytes()
    assert sha(s)==r['H_sha256']
    return r,p,mat(s,r['n'],r['n']-r['k'])
def parseres(x):
    return int(x['d']),list(map(int,np.flatnonzero(x['L'])+1)),int(x['T']),int(x['R'])
def fulltest():
    from codedistance import distance as stock
    q=qm.loadq()
    import inspect
    for func in ['codeDistance','NonZeroVecRand','randomLO','decoderDist','HL2DEM','bposdDecode','QDistEvol','StimCodeDist']:
        assert inspect.getsource(getattr(q,func))==inspect.getsource(getattr(stock,func))
    seed=347
    for name in ['CT_5','AJ_13','xu_16','CT_100','BZ_23','QR200','H-102','AJ_95']:
        if name not in by:continue
        r,p,h=inputs(name);H=qm.matrix(p)
        rng=np.random.default_rng;seen=[]
        def logged(seed=None):
            seen.append(seed)
            return rng(seed)
        np.random.default_rng=logged
        try:
            a=stock.codeDistance(H,method='decoderDist',params=qm.param('bp',5),seed=seed)
        finally:np.random.default_rng=rng
        assert seen==[None]*6,(name,seen)
        t=26
        a,b=np.random.SeedSequence(seed).spawn(2)
        ra,rb=rng(a),rng(b)
        it=iter([ra]+[rb]*t)
        def controlled(s=None):
            assert s is None
            return next(it)
        np.random.default_rng=controlled
        try:
            ref=stock.codeDistance(H,method='decoderDist',params=qm.param('bp',t),seed=seed)
        finally:np.random.default_rng=rng
        assert next(it,None)is None
        tr=[];ev,c,_=qm.bp(p,seed,trials=t,trace=tr)
        assert (*ev[-1][1:],c['trials'],c['hits_first_epoch'])==parseres(ref),(name,ev[-1],parseres(ref))
        ev2,c2,_=qm.bp(p,seed,trials=t)
        assert [x[1:]for x in ev]==[x[1:]for x in ev2] and c==c2
        for _,w,s in ev:witness(r,h,s,w)
        for m in ['QDistEvol','QDistRndMW',*qm.STIM]:
            fn=qm.STIM.get(m,m);args=qm.param(m,200)
            result=stock.codeDistance(H,method=fn,params=dict(args),seed=seed)
            ref2=q.codeDistance(H,method=fn,params=dict(args),seed=seed)
            assert parseres(result)==parseres(ref2),(name,m)
        print(name,'5 trials',len(seen),'unseeded streams, deterministic repeat matches stock under supplied streams',t,ev[-1][1],flush=True)
def fixed(m,name,seed=347):
    r,p,h=inputs(name)
    if m=="BP-OSD":e,c,t=qm.bp(p,seed,trials=10000)
    elif m in qm.STIM:e,c,t=qm.stim(p,m,seed)
    else:
        assert m in ('QDistRndMW','QDistEvol')
        q=qm.loadq();start=time.monotonic();H=qm.matrix(p)
        with contextlib.redirect_stdout(io.StringIO()):
            x=q.codeDistance(H,method=m,params=qm.param(m,10000),seed=seed)
        w,s,n,b=parseres(x);t=time.monotonic()-start
        e=[[t,w,s]];c=dict(trials=n,hits_first_epoch=b)
    for _,w,s in e:witness(r,h,s,w)
    if m not in qm.STIM:assert e and c['trials']==10000
    return dict(name=name,method=m,seed=seed,H=r['H_sha256'],seconds=t,counts=c,events=e)
def verify(o):
    r,p,h=inputs(o['name']);m=o['method'];e=o['events'];c=o['counts']
    assert o['H']==r['H_sha256'] and o['seed']==347 and o['seconds']>0
    for j,(t,w,s) in enumerate(e):
        assert 0<t<=o['seconds'] and (not j or e[j-1][0]<=t and e[j-1][1]>w)
        witness(r,h,s,w)
    if m not in qm.STIM:assert e and c['trials']==10000
    if m=='BP-OSD':assert len(c['improved_at'])==len(e) and 1<=min(c['improved_at'])<=max(c['improved_at'])<=10000
def run(mode,rank=0,tasks=1):
    ready();q=qm.loadq()
    print(mode,rank,tasks,platform.platform(),sys.version.split()[0],{n:version(n)for n in ['numpy','numba','ldpc','sinter','stim','scipy','codedistance']},flush=True)
    if mode=='test':return fulltest()
    order=list(by);random.Random(19262765).shuffle(order)
    order.sort(key=lambda i:('BP-OSD'in by[i]['local']))
    f=Path("results/ghext");f.mkdir(exist_ok=True,parents=True)
    methods={"bp":['BP-OSD'],"q":['QDistEvol','QDistRndMW'],"stim":list(qm.STIM)}[mode]
    for j,i in enumerate(order):
        if j%tasks!=rank:continue
        for m in methods:
            p=f/(m+'-'+i+'.json')
            if p.exists():verify(json.loads(p.read_bytes()));continue
            u=fixed(m,i);verify(u);tmp=p.with_suffix('.tmp'+str(os.getpid()))
            tmp.write_text(json.dumps(u,separators=(',',':'))+'\n');tmp.replace(p)
            print(j,m,i,u['events'][-1][1] if u['events']else '-',round(u['seconds'],3),flush=True)
if __name__=="__main__":run(sys.argv[1],int(os.getenv('SLURM_PROCID',sys.argv[2]if len(sys.argv)>2 else 0)),int(os.getenv('SLURM_NTASKS',sys.argv[3]if len(sys.argv)>3 else 1)))
