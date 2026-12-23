"""Reproducible, one-thread external exact distance controls on classical H."""
from pathlib import Path
import math,os,re,sys,time,json,tempfile,subprocess,signal,resource,sys
import qpanel as qp
from prepare import digest
P=Path
def now():return time.clock_gettime(time.CLOCK_MONOTONIC)
qp.now=now
QSF=['Qubitserf-BZ','Qubitserf-CC','Qubitserf-MITM']
PROOFS=['QEDist','TropiDist',*QSF]
def guard():
    if sys.platform=="linux":
        n=6*2**30
        resource.setrlimit(resource.RLIMIT_AS,(n,n))
def call(cmd,cwd,rem,env):
    p=subprocess.Popen(cmd,cwd=cwd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,preexec_fn=guard,start_new_session=True)
    killed=False
    try:o,e=p.communicate(timeout=max(.001,rem))
    except subprocess.TimeoutExpired:
        # A process group unique to this invocation, including the solver's worker process.
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        o,e=p.communicate();killed=True
    return o.decode(errors='replace'),e.decode(errors='replace'),p.returncode,killed
def solve(path,h,m,b,sec):
    start=now()
    ev=[];lo=hi=None;support=[];term='limit';cert=None
    summary={}
    with tempfile.TemporaryDirectory()as d:
        wd=P(d)
        env=dict(os.environ,TMPDIR=d,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        p=path.resolve()
        if m in QSF:
            mode=m.split('-')[1].lower()
            cmd=[str(b/'qsf'),mode,str(p)]
        elif m=='QEDist':
            a=p.read_bytes().splitlines();x=dict(schema='cssdist.code.v1',name=h['id'],n=h['n'],
                  hx=[[j for j,c in enumerate(r)if c==49]for r in a],hz=[])
            (wd/'code.json').write_text(json.dumps(x,separators=(',',':')))
            cmd=[str(b/'qedist-cli'),'certify','code.json','--exact','--sector','z','--threads','1',
                 '--protocol','w30-auto','--timeout',str(max(.005,sec-(now()-start)-min(.65,.15*sec))),'--json']
        else:
            assert m=='TropiDist'
            n=h['n']
            (wd/'I.mtx').write_text('%%MatrixMarket matrix coordinate integer general\n'+f'{n} {n} {n}\n'+''.join(f'{j} {j} 1\n'for j in range(1,n+1)))
            env['PYTHONPATH']=str(P(env.get('TROPIDIST','external-c/tropidist')).resolve())+':'+env.get('PYTHONPATH','')
            cmd=[sys.executable,'-m','cdist','--matrices',str(p.with_suffix(".mtx")),'I.mtx','--threads','1',
                 '--time-limit',str(max(.005,sec-(now()-start)-min(1.7,.45*sec))),'--out','answer.json']
        summary.update(prep=now()-start)
        out,err,rc,killed=call(cmd,d,sec-(now()-start)-.02,env)
        stamp=now()-start
        summary.update(rc=rc,killed=killed,invocation=stamp,messages=err[-420:])
        if m in QSF:
            logs=[int(x)+1 for x in re.findall(r'(?im)^(?:Z-)?distance bound: >(\d+)$',err)]
            summary['steps']=logs
            if logs and stamp<=sec:lo=max(logs)
            if rc==0:
                x=next(l for l in out.splitlines()if l.startswith("OUTPUT "))
                r,lower,valid,levels=map(int,x.split()[1:5])
                summary.update(distance=r,internal_lower=lower,level=levels,proven=bool(valid))
                if valid and stamp<=sec:
                    assert 0<r<=h['n'] and (not lo or lo<=r)
                    lo=hi=r;cert=stamp;term='proved'
                elif not valid:term='unresolved'
            elif not killed:
                term='memory' if rc==76 or 'bad_alloc'in err or 'Memory capacity' in err else 'solver_exit'
        elif m=='QEDist':
            if rc in (0,10,75):
                v=json.loads(out)
                assert v['code']==h['id'] and v['n']==h['n']and v['k']==h['k']
                assert v['sector']=='z' and v['cores']==1 and v['coverage_scope']=='full'
                summary['solver']={k:v.get(k)for k in ('status','case','sector','cores','cutoff','nodes','exact_distance','witness_verified',
                    'last_excluded_cutoff','sectors_completed','sectors_planned','distance_lower_bound','distance_upper_bound','coverage_scope')}
                if v['witness']is not None:
                    assert v['witness_verified']
                    support=[j+1 for j in v['witness']]
                    assert len(support)==v['distance_upper_bound']
                t=now()-start
                if t<=sec:
                    lo=v['distance_lower_bound'];hi=v['distance_upper_bound']
                    if v.get('exact_distance')is not None:
                        assert lo==hi==v['exact_distance'] and rc==0
                        term='proved';cert=t
                    elif v['status']!='timeout':term='unresolved'
            elif not killed:
                summary['out']=out[-220:]
                term='memory' if 'memory allocation'in err else 'solver_exit'
        else:
            record=wd/'answer.json'
            if rc==0 and record.exists():
                x=json.loads(record.read_bytes())
                detail=json.loads(x['notes']) if x.get('notes')else {}
                assert x['cols']==x['obs']==h['n'] and x['threads']==1 and detail.get('kernel_threads',1)==1
                summary['solver']={k:x.get(k)for k in ('threads','status','lower_bound','upper_bound','seconds','trace','witness_ok','value_only','peak_rss_mb','config')}
                summary['stop']=str(detail.get('stop_reason',detail.get('error','')))[:360]
                if x['witness']:
                    assert x['witness_ok']
                    support=[j+1 for j in x['witness']];assert len(support)==x['upper_bound']
                t=now()-start
                if t<=sec:
                    lo=x['lower_bound'];hi=x['upper_bound']
                    if x['status']=='exact':
                        assert lo==hi and lo>0
                        term='proved';cert=t
                    elif x['status']!='timeout':
                        term='memory' if 'mem' in x['status'] or 'alloc' in summary['stop'] else 'unresolved'
            elif not killed:term='solver_exit'
        if support:ev.append([now()-start,len(support),support])
        wall=now()-start
        return dict(method=m,wall=wall,events=ev,term=term,counts=summary,proof_time=cert,lower=lo,upper=hi)
def one(path,h,m,b,sec,seed,spec):
    b=b.resolve()
    data=path.read_bytes()
    if m not in PROOFS:
        from certarena import one as parent
        return parent(path,h,m,b,sec,seed,spec)
    if m=='TropiDist':path.with_suffix(".mtx").read_bytes()
    v=solve(path,h,m,b,sec)
    qp.verify(h,data,v['events'],v['wall'])
    w=[x[1] for x in v['events'] if x[0]<=sec]
    if v['term']=='proved':
        assert 0<v['proof_time']<=sec and v['lower']==v['upper']
        if w:assert w[-1]==v['upper']
    v.update(weight=w[-1]if w else None)
    return v
def preparepy():
    assert digest(P(os.environ['BINDIR'],'qedist-cli').read_bytes())==json.load(open("external-c/certified.json"))['QEDist']['binaryLinux']
    return 'QEDist 1.0, TropiDist dp=2, Qubitserf CPU'

