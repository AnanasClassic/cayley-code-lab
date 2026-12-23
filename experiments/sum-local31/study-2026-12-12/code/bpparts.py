"""Parallel work only for replay by trial count. There is no comparison of wall times here."""
import qecaudit as q
import qecmethods as qm
import time,os,json,sys,socket
from pathlib import Path
import numpy as np
from collections import Counter
from prepare import digest

def piece(i,start,count,seed=347,trace=None):
    info,p,a=q.inputs(i);src=qm.loadq()
    start_clock=time.monotonic()
    h=qm.matrix(p)
    ga,gb=(np.random.default_rng(s)for s in np.random.SeedSequence(seed).spawn(2))
    t=0;events=[];at=[];best=h.shape[1]+1;coords={};hist={}
    def calc(*args):
        d,ix,prior,n=src.HL2DEM(*args);coords.update(ix=ix,n=n)
        return d,ix,prior,n
    def push(w,x):
        nonlocal best
        if w and w<best:
            supp=(np.flatnonzero(x)+1).tolist();best=int(w)
            stamp=time.monotonic()-start_clock
            q.witness(info,a,supp,int(w))
            at.append(t+start);events.append([stamp,int(w),supp])
    def update(w,arr,*args):
        res=src.mwUpdate(w,arr,*args)
        if args:
            if trace is not None:trace.append((int(w),arr[0].tobytes()))
            if w<args[0][0]:push(w,src.DEM2L(arr[0],coords["ix"],coords["n"],1))
        return res
    randomlo=qm.use(src.randomLO,NonZeroVecRand=lambda k:src.NonZeroVecRand(k,seed=gb))
    def step(*args):
        nonlocal t
        t+=1
        return randomlo(*args)
    basic=qm.use(src.decoderDist,randomLO=step,mwUpdate=update)
    def sub(H,L,params):
        assert params.get('addStabs',0)==0 and params.get('randomLO',1)==1 and params.get('permuteDEM',1)==1
        # Both shapes are those after the upstream transformation.
        for _ in range(start):
            src.NonZeroVecRand(len(L),seed=gb);ga.permutation(H.shape[1])
        result=basic(H,L,params,seed=ga)
        hist.update({int(j):int(v)for j,v in enumerate(result[2])if v})
        return result
    fn=qm.use(src.codeDistance,decoderDist=sub,HL2DEM=calc)
    v=fn(h,method='decoderDist',params=qm.param('decoderDist',count),seed=seed)
    assert int(v['T'])==t==count==sum(hist.values())
    if v['d']and np.any(v['L']):push(int(v['d']),v['L'])
    return dict(name=i,seed=seed,H=info['H_sha256'],offset=start,size=count,seconds=time.monotonic()-start_clock,
                histogram=hist,improved_at=at,events=events)
def assemble(V,total=10000):
    first=V[0];j=0;ev=[];at=[];clock=0.;hist=Counter()
    for x in sorted(V,key=lambda a:a['offset']):
        assert all(first[k]==x[k]for k in ('name','seed','H')) and x['offset']==j and len(x['improved_at'])==len(x['events'])
        assert sum(x['histogram'].values())==x['size']
        hist.update({int(m):c for m,c in x['histogram'].items()})
        for l,(t,w,s)in zip(x['improved_at'],x['events']):
            assert j<l<=j+x['size'] and 0<t<=x['seconds']
            if not ev or w<ev[-1][1]:
                ev.append([t+clock,w,s]);at.append(l)
        j+=x['size'];clock+=x['seconds']
    assert j==total and ev and sum(hist.values())==total
    r=dict(name=first['name'],method='BP-OSD',seed=first['seed'],H=first['H'],seconds=clock,
        counts=dict(trials=total,epochs=1,improved_at=at,hits_first_epoch=hist[ev[-1][1]],source=qm.QHASH),events=ev,
        sum_of_segment_times=True,segments=len(V))
    if total==10000:q.verify(r)
    return r
def qa():
    # Cross several transitions, including a segment with no improvement on previous segments.
    for i,L in [('CT_5',70),('CT_21',101),('CT_63',111),('CT_100',52),('BZ_14',10),('AJ_07',35),('H-102',9)]:
        if i not in q.by:continue
        r,p,h=q.inputs(i);A=[];B=[]
        ev,c,t=qm.bp(p,347,trials=L,trace=A)
        cut=[0,1,3,L//2,L-1,L]
        parts=[piece(i,j,k-j,347,B)for j,k in zip(cut,cut[1:])]
        v=assemble(list(reversed(parts)),L)
        assert A==B and c==v['counts'] and [x[1:]for x in ev]==[x[1:]for x in v['events']],(i,c,v['counts'])
        print('match',i,L,len(A),v['events'][-1][1],flush=True)
def main():
    root=Path('results/bpparts')
    plan=(root/'plan.json').read_bytes()
    u=json.loads(plan)
    assert u['source']==digest(Path('ghcheck/benchmarks.zip').read_bytes())
    rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    qm.loadq()
    if rank==0:qa()
    for j in range(rank,len(u['groups']),nt):
        i,start,count,t=u['groups'][j]
        path=root/f'{j:05d}.json'
        if path.exists():
            x=json.load(open(path));assert (x['name'],x['offset'],x['size'],x['plan'])==(i,start,count,digest(plan));continue
        v=piece(i,start,count)
        v.update(plan=digest(plan),cpu=cpus,rank=rank,tasks=nt,host=socket.gethostname(),job=os.environ.get('SLURM_JOB_ID'))
        tmp=path.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_text(json.dumps(v,separators=(',',':'))+'\n');tmp.replace(path)
        print('complete',j,i,start,count,round(v['seconds'],3),round(t,1),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='qa':qa()
    else:main()
