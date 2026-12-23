"""One additional method. Never modify inputs or competitor outputs."""
import concurrent.futures, csv, gzip, hashlib, json, os, random, socket, statistics, subprocess, sys, time
from pathlib import Path
from collections import Counter
from datetime import datetime
from functools import lru_cache

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'night15'/'largedense'
TARGET=HERE/'results'
EXE=HERE/'local31'
SOURCE='da8767cd54e4b756c9431bd0c0bb916d6ab8b9b2a54c19a06e1402ddefa016f2'
METHOD='local31'
def sha(data):return hashlib.sha256(data).hexdigest()
def log(*args):print(datetime.now().astimezone().isoformat(timespec='seconds'),*args,flush=True)

def plan():
    raw=(BASE/'plan.json').read_bytes()
    if sha(raw)!=SOURCE:raise RuntimeError('original plan differs')
    p=json.loads(raw)
    assert p['seconds']==600 and p['seeds']==[155503] and len(p['H'])==24
    assert all(m in p['methods'] for m in ('SUM8192','Sisyphus'))
    assert Counter((h['n'],4*h['k']//h['n']) for h in p['H'].values())==Counter({(n,r):2 for n in [1536,2048,3072,4096] for r in (1,2,3)})
    return dict(H=p['H'],seeds=p['seeds'],seconds=p['seconds'],methods={METHOD:['local31','local31-dense']},
                source_plan=SOURCE,solver_sha256=sha((HERE/'local31.cpp').read_bytes()),
                policy='Tiles for half rate, Blend otherwise on this dense grid. 16-bit table address cap.')
def load():
    b=(HERE/'plan.json').read_bytes()
    p=json.loads(b)
    if p!=plan():raise RuntimeError('local31 plan mismatch')
    return p,sha(b)

def verify(path,h,events,wall):
    b=path.read_bytes();assert sha(b)==h['sha256']
    lines=b.splitlines();assert len(lines)==h['n']-h['k'] and all(len(l)==h['n'] for l in lines)
    rows=[int(row[::-1],2)for row in lines]
    prev=h['n']+1;last=0
    assert events
    for t,w,cols in events:
        assert last<=t<=wall+.00003 and 0<w==len(cols)==len(set(cols))<prev and 1<=min(cols)<=max(cols)<=h['n']
        x=sum(1<<(c-1)for c in cols)
        assert not any((v&x).bit_count()%2 for v in rows)
        last=t;prev=w

def native(path,h,binary,seconds,seed,passes=0):
    mode='local31-dense'
    env=dict(os.environ)
    for k in ('VALIDATE','FLOOR_WORK','ROUNDS'):env.pop(k,None)
    if passes:env['VALIDATE']='1'
    stamp=time.time()
    origin=time.clock_gettime(time.CLOCK_MONOTONIC)
    cmd=[str(binary),str(path),mode,str(seed),str(seconds),str(origin)]
    if passes:cmd.append(str(passes))
    p=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=seconds+25)
    wall=time.clock_gettime(time.CLOCK_MONOTONIC)-origin
    if p.returncode:raise RuntimeError((path,p.returncode,p.stderr[-500:]))
    events=[];trace=[];counts={}
    for line in p.stdout.splitlines():
        a=line.split()
        if a[0]=='W':events.append([float(a[1]),int(a[2]),list(map(int,a[3:]))])
        if a[0]=='S':counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,a[1:-1])))
        if a[0] in ('U','F'):trace.append(a)
    counts['trace']=trace
    route=next(x for x in trace if x[:2]==['F','route'])
    assert list(map(int,route[3:5]))==[h['n'],h['k']] and route[2][0]==('j' if h['n']==2*h['k'] else 'b')
    assert (counts['bases']==passes if passes else wall>=.95*seconds and counts['bases']>0)
    assert events and events[-1][0]<=seconds
    verify(path,h,events,wall)
    return dict(method=METHOD,started=stamp,wall=wall,events=events,counts=counts,on_time=len(events),seed=seed,host=socket.gethostname(),binary=sha(binary.read_bytes()))
def name(i,s,m):return f'{i}_{s}_{m}.json.gz'
def read(i,s,m,h,digest,sec):
    dest=(TARGET if m==METHOD else BASE)/name(i,s,m)
    a=json.loads(gzip.decompress(dest.read_bytes()))
    assert (a['id'],a['seed'],a['method'],a['plan'])==(i,s,m,digest)
    assert a['wall']>=.95*sec and a['on_time']==sum(u<=sec for u,w,c in a['events'])>0
    verify(BASE/(i+'.txt'),h,a['events'],a['wall'])
    return a

def job(args):
    cpu,i,h,s,sec,digest=args
    if cpu is not None:os.sched_setaffinity(0,{cpu})
    dst=TARGET/name(i,s,METHOD)
    if dst.exists():
        read(i,s,METHOD,h,digest,sec);log('confirmed existing',i);return
    log('start',i,'seed',s,'cpu',cpu)
    v=native(BASE/(i+'.txt'),h,EXE,sec,s)
    v.update(id=i,plan=digest,cpu=[cpu])
    tmp=dst.with_suffix('.tmp')
    with tmp.open('wb')as f:
        f.write(gzip.compress(json.dumps(v).encode()));f.flush();os.fsync(f.fileno())
    os.link(tmp,dst);tmp.unlink()
    log('done',i,'weight',v['events'][-1][1],'wall',round(v['wall'],3))

def compare(p,digest):
    methods=[METHOD,'SUM8192','Sisyphus']
    rows=[];missing=[]
    for i,h in sorted(p['H'].items()):
        for s in p['seeds']:
            v={}
            for m in methods:
                try:v[m]=read(i,s,m,h,digest if m==METHOD else SOURCE,p['seconds'])
                except FileNotFoundError:missing.append(name(i,s,m))
            if len(v)!=3:continue
            for sec in (1,10,60,120,300,600):
                scores=[min((w for t,w,c in v[m]['events'] if t<=sec),default=None)for m in methods]
                rows.append([i,h['n'],h['k'],s,sec,*scores])
    with (HERE/'comparison.csv').open('w')as f:
        wr=csv.writer(f);wr.writerow(['matrix','n','k','seed','seconds',*methods]);wr.writerows(rows)
    with (HERE/'summary.csv').open('w')as f:
        wr=csv.writer(f);wr.writerow(['n','seconds','complete_matrices','local31_mean','SUM_mean','Sisyphus_mean','opponent','local31_wins','ties','losses'])
        for n in ['all',1536,2048,3072,4096]:
            for sec in (1,10,60,120,300,600):
                a=[r[5:]for r in rows if r[4]==sec and (r[1]==n or n=='all') and None not in r]
                if not a:continue
                for j in [1,2]:
                    wr.writerow([n,sec,len(a),*[statistics.mean(x)for x in zip(*a)],methods[j],sum(x[0]<x[j] for x in a),sum(x[0]==x[j]for x in a),sum(x[0]>x[j]for x in a)])
    log('complete comparisons',sum(x[4]==600 for x in rows),'missing',missing)
    if missing:raise RuntimeError('Incomplete comparisons. Other queues are read-only.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Checks require assertions')
    p,digest=load()
    if sys.argv[1:]==['compare']:compare(p,digest);sys.exit()
    assert sys.argv[1:]==['start']
    TARGET.mkdir(exist_ok=True)
    H=p['H']
    for i,h in H.items():assert sha((BASE/(i+'.txt')).read_bytes())==h['sha256']
    for i,h in H.items():
        if h['n']==4096 and i.endswith('-0'):
            v=native(BASE/(i+'.txt'),h,EXE,180,72,2)
            log('pilot',i,v['counts']['bases'],v['on_time'])
    jobs=list(H);random.Random(15122026).shuffle(jobs)
    cpus=sorted(os.sched_getaffinity(0))
    args=[(cpus[j%len(cpus)],i,H[i],p['seeds'][0],p['seconds'],digest)for j,i in enumerate(jobs)]
    log('plan',digest,'binary',sha(EXE.read_bytes()),'jobs',len(jobs),'cpus',cpus)
    # Fixed CPU per lane, including machines with fewer CPUs than jobs.
    failed=[]
    for offset in range(0,len(args),len(cpus)):
        batch=args[offset:offset+len(cpus)]
        with concurrent.futures.ProcessPoolExecutor(max_workers=len(batch))as pool:
            futures={pool.submit(job,arg):arg[1]for arg in batch}
            for fut in concurrent.futures.as_completed(futures):
                try:fut.result()
                except Exception as e:log('failure',futures[fut],repr(e));failed.append(futures[fut])
    log('finished',len(args)-len(failed),'of',len(args),'failed',failed)
    compare(p,digest)
