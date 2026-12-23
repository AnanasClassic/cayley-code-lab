"""Scientific distance estimators, pinned upstream versions, no changes to search decisions.
Only classical H (tB=1) and the side ker(H) modulo the zero subspace are used."""
from pathlib import Path
from time import monotonic as now
import hashlib,inspect,sys,types,importlib.util,importlib.metadata
import numpy as np
QHASH="f2db762b42194aff229573f49a5a503d2e5fb7759135d85d5733cf18929c0dc5"
SHASH="72199a995f32c0362ea3ac8aa18012412cf65f601ba034ca722a33a4f6da7061"
STIM=dict(GEStim="GraphLikeErrorStim",CCStim="ColourCodeDistStim",UEStim="UndetectableErrorStim")
def version(name):return importlib.metadata.version(name)
def loadq():
    assert version('codedistance')=='0.0.6' and version('ldpc')=='2.4.1' and version('stim')=='1.16.0'
    spec=importlib.util.find_spec("codedistance");p=Path(spec.origin).parent
    f=p/'distance.py';s=f.read_bytes();assert hashlib.sha256(s).hexdigest()==QHASH
    # Keep upstream arithmetic and decoder. Optional MIP bindings are not loaded by this study.
    k='distance_classical_006'
    if k+'.distance' in sys.modules:return sys.modules[k+'.distance']
    pkg=types.ModuleType(k);pkg.__path__=[str(p)];pkg.__package__=k;sys.modules[k]=pkg
    text=s.decode()
    lines=['import gurobipy as gp','from gurobipy import GRB','import ortools','import ortools.linear_solver','import ortools.linear_solver.pywraplp']
    for line in lines:
        assert text.count(line+'\n')==1
        text=text.replace(line+'\n','\n')
    m=types.ModuleType(k+'.distance');m.__file__=str(f);m.__package__=k;sys.modules[m.__name__]=m
    exec(compile(text,str(f),'exec'),vars(m))
    return m
def matrix(path):
    lines=Path(path).read_bytes().splitlines();return np.frombuffer(b''.join(lines),np.uint8).reshape((len(lines),-1))-48
def param(m,t):
    return dict(LOCheck=0,iterCount=t,maxTime=5,nThreads=1,sMut=.2,pMut=6.0 if m=='QDistRndMW' else 2.0)
class StopTrials(Exception):pass
def use(fn,**items):return types.FunctionType(fn.__code__,dict(vars(sys.modules[fn.__module__]),**items),fn.__name__,fn.__defaults__)
def bpdriver(q,seed,trial=lambda:None,observe=lambda *x:None,trace=None):
    """Use two reproducible draws in places where the wrapper omits the seed.
    Exactly the original permutation and nonzero-vector sampling distributions.
    Every trial runs in the upstream decoder. No modification of the LDPC kernels."""
    a,b=np.random.SeedSequence(seed).spawn(2)
    ra,rb=np.random.default_rng(a),np.random.default_rng(b)
    def draw(k):return q.NonZeroVecRand(k,seed=rb)
    randomlo=use(q.randomLO,NonZeroVecRand=draw)
    coords={}
    def hl(*args):
        d,ix,prior,n=q.HL2DEM(*args);coords.update(ix=ix,n=n)
        return d,ix,prior,n
    def step(*args):
        trial()
        return randomlo(*args)
    def update(w,arr,*args):
        ans=q.mwUpdate(w,arr,*args)
        if args:
            if trace is not None:trace.append((int(w),arr[0].tobytes()))
            if w<args[0][0]:observe(int(w),q.DEM2L(arr[0],coords["ix"],coords["n"],1))
        return ans
    decoder=use(q.decoderDist,randomLO=step,mwUpdate=update)
    def seeded(h,l,params):return decoder(h,l,params,seed=ra)
    return use(q.codeDistance,decoderDist=seeded,HL2DEM=hl)
def bp(path,seed,seconds=None,trials=10000,trace=None):
    q=loadq();start=now()
    h=matrix(path);n=h.shape[1];t=0;events=[];best=n+1;epochs=0;total=0
    def tick():
        nonlocal t
        if seconds is not None and now()-start>=seconds:raise StopTrials
        t+=1
    def emit(w,x):
        nonlocal best
        if w and w<best:
            pos=(np.flatnonzero(x)+1).tolist();stamp=now()-start
            assert len(pos)==w
            if seconds is None or stamp<=seconds:
                events.append([stamp,w,pos,t]);best=w
    while seconds is None or now()-start<seconds:
        s=seed+1000003*epochs;f=bpdriver(q,s,tick,emit,trace)
        try:
            v=f(h,method='decoderDist',params=param('decoderDist',trials),seed=s)
        except StopTrials:break
        assert int(v['T'])==trials and t==(epochs+1)*trials
        if v['d']and np.any(v['L']):emit(int(v['d']),v['L'])
        if epochs==0:total=int(v['R'])
        epochs+=1
        if seconds is None:break
    return [e[:3]for e in events],dict(trials=t,epochs=epochs,improved_at=[e[3] for e in events],hits_first_epoch=total,source=QHASH),now()-start
def stim(path,m,seed):
    q=loadq();start=now();h=matrix(path);d=STIM[m]
    x=q.codeDistance(h,method=d,params=param(m,10000),seed=seed)
    support=(np.flatnonzero(x['L'])+1).tolist()
    t=now()-start
    assert len(support)==int(x['d'])
    return ([[t,len(support),support]]if support else []),dict(source=QHASH,trials=int(x['T']),status='word' if support else 'no_word'),t
def loads():
    from sisyphus_qec import search as m
    assert version('sisyphus-qec')=='0.2.1'and hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()==SHASH
    return m
_record=None
_timed=None
def _capture(w,x,t,n):
    if _record is not None:_record(int(w),x,int(t),int(n))
def timed_island():
    from numba import objmode
    import sisyphus_qec.chain_compact as c
    c._capture=_capture
    global _timed
    if _timed is None:
        assert hashlib.sha256(Path(c.__file__).read_bytes()).hexdigest()=="a5aa9c727b54540c72a2d512432d6036207bda9c09302af196c31dabb75d3706"
        s=inspect.getsource(c._run_island_compact.py_func)
        line='                _expand_compact(shot_cw, shot_S, ms, piv_all[w], slot_all[w], rw, best_cw, nw)'
        assert s.count(line)==1
        s=s.replace('@njit(cache=True, nogil=True)','@njit(cache=False, nogil=True)').replace(line,line+'\n                with objmode():\n                    _capture(best_w,best_cw,t,n_cols)')
        env=dict(vars(c),objmode=objmode,_capture=_capture)
        exec(compile(s,'<Sisyphus-0.2.1: clock>','exec'),env)
        _timed=env['_run_island_compact']
    return _timed
def side(path,seed,seconds=None,trials=250000,raw=False):
    """One CPU. Timestamp a complete word immediately when upstream expands it.
    No backdating by an estimated round. Default upstream horizon per island."""
    global _record
    import sisyphus_qec.chain_compact as c
    original_island=c._run_island_compact
    if not raw:c._run_island_compact=timed_island()
    m=loads();start=now();h=matrix(path);n=h.shape[1];best=n+1;events=[];completed=0;counts=[]
    basis=np.eye(n,dtype=np.uint8)
    def got(w,x,r,width):
        nonlocal best
        if width==n and w<best:
            bits=np.unpackbits(np.asarray(x,dtype='<u8').view(np.uint8),bitorder='little')[:n]
            pos=(np.flatnonzero(bits)+1).tolist()
            assert w==len(pos)>0
            stamp=now()-start
            if seconds is None or stamp<=seconds:
                events.append([stamp,w,pos]);best=w;counts.append([completed+1,r])
    _record=got
    original=m._run_task_inproc
    def observe(*args,**kw):
        nonlocal best,completed
        z=original(*args,**kw);w=int(z[1]);completed+=1
        if 0<w<best:
            c=np.unpackbits(np.asarray(z[2],dtype='<u8').view(np.uint8),bitorder='little')[:n]
            pos=(np.flatnonzero(c)+1).tolist()
            assert len(pos)==w and not np.any((h@c)&1),(w,len(pos))
            t=now()-start
            if seconds is None or t<=seconds:events.append([t,w,pos]);best=w;counts.append(completed)
        return z
    if not raw:m._run_task_inproc=observe
    try:
        # Many independent islands are run in a single upstream call. Use a finite
        # batch size to bound task queue and result memory for the small instances.
        loops=0;shots=0;last=0
        while seconds is None or now()-start<seconds:
            left=None if seconds is None else max(.0001,seconds-(now()-start)-min(.03,seconds*.02))
            r=m.side_distance(h,None,pair_rows=basis,num_trials=trials,num_workers=1,seed=seed+1000003*loops,
                collect_codewords=True,compact=True,time_limit=left)
            stamp=now()-start;shots+=int(r.shots);loops+=1
            if r.distance>0 and r.distance<=n:
                w=int(r.distance)
                if stamp<=(seconds or float("inf")):
                    if raw or w<best:
                        s=(np.flatnonzero(r.codewords[0])+1).tolist()
                        assert len(s)==w
                        if w<best:events.append([now()-start,w,s]);best=w;counts.append(completed)
            if seconds is None or now()-start>=seconds-min(.045,.025*seconds) or not r.shots:break
            last=stamp
    finally:
        m._run_task_inproc=original
        c._run_island_compact=original_island
        _record=None
    t=now()-start
    return events,dict(trials=shots,epochs=loops,islands=completed,improved_at=counts,source=SHASH),t
