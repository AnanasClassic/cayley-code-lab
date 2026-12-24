"""Independent exact controls and deterministic Stim calls for common48. No reference in solver inputs."""
from pathlib import Path
import math,os,re,sys,time,json,tempfile,subprocess,signal
from genmatrix import generator,check
import qpanel as qp
from prepare import digest
P=Path
def now():return time.clock_gettime(time.CLOCK_MONOTONIC)
qp.now=now
def row(m,start,events,term,*,proof=None,db=None,ub=None,details=None):
    wall=now()-start
    return dict(method=m,wall=wall,events=events,term=term,proof_time=proof,lower=db,upper=ub,counts=details or {})
def command(cmd,doc,start,sec,m,cwd,extras=None):
    env={**os.environ,'STUDY_CLOCK':str(start),**(extras or {})}
    proc=subprocess.Popen(cmd,cwd=cwd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    end=sec-(.42 if m=='CLISAT' else 0.)
    status='finished'
    try:out=proc.communicate(timeout=max(.001,end-(now()-start)))[0]
    except subprocess.TimeoutExpired:
        status='limit'
        if m=='CLISAT':
            # Ask the solver to return the incumbent, allowing for model extraction.
            proc.send_signal(signal.SIGTERM)
            try:out=proc.communicate(timeout=max(.00001,sec-(now()-start)-.02))[0]
            except subprocess.TimeoutExpired:
                proc.kill();out=proc.communicate()[0]
        else:
            proc.kill();out=proc.communicate()[0]
    stamp=now()-start
    s=out.decode(errors='replace');rc=proc.returncode
    doc.update(rc=rc,execution=round(stamp,7),outlen=len(s),brief=s[-300:])
    if status=='finished' and rc not in ((0,10,20,30)if m=='CLISAT'else (0,)):
        status='solver_exit'
    return s,status,stamp
def parse(s):
    v=[]
    for l in s.splitlines():
        p=l.split()
        if p and p[0]=='W':
            t,w,z=float(p[1]),int(p[2]),list(map(int,p[3:]))
            if len(z)<w and not s.endswith('\n'):continue
            if w and (not v or w<v[-1][1]):v.append([t,w,z])
    return v
def cpp(path,h,m,root,sec):
    with tempfile.TemporaryDirectory()as d:
        p=P(d);doc={};raw=path.read_bytes();g=None;f=path.with_suffix(".mtx")
        if m=='m4riCC':f.read_bytes()
        start=now()
        if m=='m4riCC':
            call=[str(root/'rw'),'method=2','finH='+str(f.resolve()),'wmax=0','start=-1','threads=1','debug=0','outC=words','timeout='+str(max(.005,sec-.14))]
        else:
            g=generator(path.read_bytes(),h)
            a='2' if m.startswith('GUAVA') else 'matrix dimensions'
            (p/'g').write_text(f'{h["k"]} {h["n"]} {a}\n'+'\n'.join(' '.join(t)for t in g)+'\n')
            if m in ('GUAVA-MW','GUAVA-stock'):
                call=[str(root/('mw' if m=='GUAVA-MW' else 'mwor')),'g']
            else:
                alg=5 if m.startswith('BZ')else int(m[-1])
                v=3 if m.startswith('BZ')else 5
                (p/'config.in').write_text(f'{alg}\n{v}\n1\n10\n0\n')
                call=[str(root/('bzvec' if m=='BZ-vector'else 'bz')),'g']
        doc['prep']=now()-start
        s,term,t=command(call,doc,start,sec,m,d)
        ev=parse(s);db=ub=proof=None;done=False
        if m=='m4riCC':
            v=re.findall(r'^(-?\d+)\s+(-?\d+)\s+(\d+)\s*$',s,re.M)
            if v:
                a,b,c=map(int,v[-1]);doc['bounds']=[a,b,c]
                if a>0 and t<=sec:db=a
                if b>0 and t<=sec:ub=b
                done=a==b and a>0
                if (p/'words').exists():
                    W=[list(map(int,l.split()))for l in (p/'words').read_text().splitlines()if l and not l.startswith('%')]
                    if W:
                        w,*ix=min(W)
                        if not ev or ev[-1][1]>w:ev.append([now()-start,w,ix])
                        if done:assert w==a
        else:
            match=re.search(r'(?:Minimum weight:\s*|Distance of input matrix:\s*)(\d+)',s)
            if m.startswith('BZ')or m.startswith('Table'):
                D=[list(map(int,pair))for pair in re.findall(r'End Gamma\.\s+lower:\s*(\d+)\s+upper:\s*(\d+)',s)]
                doc['finished_blocks']=len(D)
                if D:db,ub=D[-1]
            else:
                D=[list(map(int,pair))for pair in re.findall(r'lower-bound\s+([0-9]+),\s*upper-bound\s+([0-9]+)',s)]
                if D:db,ub=D[-1]
            if match and term=='finished':
                w=int(match[1]);done=w>0
                if done:db=ub=w
        if done and term=='finished' and t<=sec:
            term='proved';proof=t
        elif term=='finished':term='limit' if t>=sec or m=='m4riCC' else 'unresolved'
        ret=row(m,start,ev,term,proof=proof,db=db,ub=ub,details=doc)
        if g is not None:check(raw,h,g)
        return ret
def preparepy():
    import qecmethods as qm,numpy as np
    import ortools,ortools.linear_solver.pywraplp
    assert qm.version('ortools')=='9.15.6755'
    q=qm.loadq();q.ortools=ortools
    solver=ortools.linear_solver.pywraplp.Solver.CreateSolver('SCIP')
    assert solver is not None
    h=qm.matrix(P('inputs/H-102.txt'))
    q.HL2DEM(h,q.defaultLogicals(h,1),1,True)
    return solver.SolverVersion()
def code(path,m,b,sec):
    import qecmethods as qm,numpy as np,ortools.linear_solver.pywraplp as pywraplp
    q=qm.loadq();stamp=now()
    h=qm.matrix(path);H,ix,_,n=q.HL2DEM(h,q.defaultLogicals(h,1),1,True)
    a,l=H[:len(h)],H[len(h):]
    d={};db=ub=proof=None;answer=None;term='limit'
    if m=='MIP-SCIP':
        # The upstream function does not propagate status or lower bound.
        old=pywraplp.Solver.Solve
        class Halt(Exception):pass
        def call(solver,*args):
            d['prep']=now()-stamp
            left=sec-d['prep']-.08
            if left<=0:raise Halt
            solver.set_time_limit(int(1000*left))
            st=old(solver,*args);d['status']=st;d['finished']=now()-stamp
            lower=solver.Objective().BestBound()
            if math.isfinite(lower)and -1e8<lower<1e8:d['bound']=lower
            if st not in (0,1):raise Halt
            return st
        pywraplp.Solver.Solve=call
        try:
            w,s,detail=q.MIPDist(a,l,params={'maxTime':max(1,int(sec)),'nThreads':1})
            d['description']=detail
            if w:answer=s
        except Halt:pass
        finally:pywraplp.Solver.Solve=old
        if 'bound'in d and d['finished']<=sec:db=max(1,math.ceil(d['bound']-1e-5))
        if d.get('status')==0 and now()-stamp<=sec and answer is not None:
            term='proved';proof=now()-stamp;ub=db=w
    else:
        assert m=='CLISAT'
        with tempfile.TemporaryDirectory()as tmp:
            src=P(tmp,'case.wcnf');src.write_text(q.DEM2WCNF(a,l))
            d['prep']=now()-stamp
            if sec-d['prep']>.44:
                s,z,t=command([str(b/'sat'),'-bm','-m',str(src)],d,stamp,sec,m,tmp)
                if z=='solver_exit':term=z
                words=re.findall(r'^v ([01]+)\s*$',s,re.M)
                if words and len(words[-1])>=a.shape[1]:
                    answer=np.frombuffer(words[-1][:a.shape[1]].encode(),np.uint8)-48
                    if 's OPTIMUM FOUND' in s and t<=sec:
                        term='proved';proof=t;db=ub=int(answer.sum())
                d['objectives']=[int(x)for x in re.findall(r'^o (\d+)\s*$',s,re.M)][-6:]
    ev=[]
    if answer is not None:
        idx=(np.flatnonzero(q.DEM2L(answer,ix,n,1))+1).tolist()
        ev.append([now()-stamp,len(idx),idx])
    return row(m,stamp,ev,term,proof=proof,db=db,ub=ub,details=d)
def stim(path,m,sec):
    import qecmethods as qm,resource
    start=now()
    with tempfile.TemporaryDirectory()as tmp:
        dest=P(tmp,'out')
        pid=os.fork()
        if pid==0:
            try:
                # A runaway combinatorial queue must not evict other paired trials.
                cap=5*2**30
                resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
                ev,c,t=qm.stim(path,m,81000187)
                dest.write_text(json.dumps((ev,c,t)))
            except BaseException as ex:
                dest.write_text(json.dumps(([],{'error':repr(ex)[:260]},0.)))
            finally:os._exit(0)
        while True:
            u,st=os.waitpid(pid,os.WNOHANG)
            if u:break
            if now()-start>=sec:
                os.kill(pid,signal.SIGKILL);os.waitpid(pid,0)
                return row(m,start,[],'limit')
            time.sleep(.005)
        if not dest.exists():return row(m,start,[],'solver_exit',details=dict(status=st))
        ev,c,t=json.loads(dest.read_bytes())
        if ev:ev[0][0]=now()-start
        return row(m,start,ev,'solver_exit' if 'error'in c else ('word' if ev else 'no_word'),details=c)
def layered(path,m,b,sec,seed):
    import chainsolve as cs,flatdistance as f
    start=now();n,H=f.read_checks(path)
    v=cs.solve(n,H,method='peel-hybrid',power=23,seconds=max(.001,sec-(now()-start)-.27),seed=seed,exe=b/'chainmeet')
    t=now()-start
    ev=[[t,v['weight'],v['support']]]
    v.pop('support')
    pr=t if v['exact']else None
    return row(m,start,ev,'proved'if pr is not None else 'limit',proof=pr,db=v['lower'] if t<=sec else None,ub=v['weight'] if t<=sec else None,details=v)
def one(path,h,m,b,sec,seed,method):
    b=b.resolve()
    data=path.read_bytes()
    if m=='local':
        ev,counts,t=qp.native(b,path,method,m,seed,sec)
        v=dict(method=m,wall=t,events=ev,term='search',counts=counts,lower=None,upper=None,proof_time=None)
    elif m in ('CLISAT','MIP-SCIP'):v=code(path,m,b,sec)
    elif m in qp.STIM:v=stim(path,m,sec)
    elif m=='peel':v=layered(path,m,b,sec,seed)
    else:v=cpp(path,h,m,b,sec)
    qp.verify(h,data,v['events'],v['wall'])
    w=[x[1] for x in v['events'] if x[0]<=sec]
    if v['proof_time']is not None and v['proof_time']>sec:
        v['term']='late';v['proof_time']=None
    v.update(weight=w[-1]if w else None)
    if w and v['term']=='proved':assert w[-1]==v['upper'],(m,w,v)
    return v
