"""One process per CPU, measurements on fresh H. Python -B, assertions required."""
from pathlib import Path
import datetime, itertools, json, os, sys, time, gzip, subprocess, traceback
import multiprocessing as mp
from schedule import digest, generate, METHODS, DURATION, LANES
assert __debug__
COMMAND = {'area': ('./area','area'), 'model':('./model','model'),
           'SUM':('./sum8192','sum-0-15-4'), 'local31':('./local31','local31-dense')}
def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def read_h(path, meta):
    raw=Path(path).read_bytes()
    assert digest(raw)==meta['sha']
    rows=[int(r[::-1],2) for r in raw.splitlines()]
    assert len(rows)==meta['n']-meta['k']
    return rows
def verify(events,rows,h,sec):
    last=0.;best=h['n']+1
    assert events
    for ts,w,indices in events:
        assert 0<=last<=ts<=sec and 0<w==len(indices)<best
        assert indices==sorted(set(indices)) and 1<=indices[0] and indices[-1]<=h['n']
        x=sum(1<<(j-1) for j in indices)
        assert not any((row & x).bit_count() & 1 for row in rows)
        last=ts;best=w
    return best
def native(path,m,seed,sec,passes=None):
    cmd=COMMAND[m]
    env=os.environ.copy()
    for name in ('VALIDATE','ROUNDS','FLOOR_WORK'):env.pop(name,None)
    if passes is not None:env['VALIDATE']='1'
    start=time.clock_gettime(time.CLOCK_MONOTONIC)
    proc=subprocess.run([cmd[0],str(path),cmd[1],str(seed),str(sec),str(start)]+([] if passes is None else [str(passes)]),
                        capture_output=True,text=True,env=env,timeout=sec+35)
    wall=time.clock_gettime(time.CLOCK_MONOTONIC)-start
    if proc.returncode:raise RuntimeError((m,proc.returncode,proc.stderr[-320:],proc.stdout[-240:]))
    events=[];detail=[];stats=None
    for line in proc.stdout.splitlines():
        p=line.split()
        if not p:continue
        if p[0]=='W':events.append([float(p[1]),int(p[2]),list(map(int,p[3:]))])
        else:detail.append(line)
        if p[0]=='S':stats=list(map(int,p[1:-1]))
    assert stats and stats[0]>0
    if passes:assert stats[0]==passes
    assert sum(s.startswith('U ') for s in detail)==len(events)
    if m=='area':
        d=[s.split() for s in detail if s.startswith('A ')]
        b=next(s.split() for s in detail if s.startswith('B '))
        p=next(s.split() for s in detail if s.startswith('P '))
        assert d and float(b[2])>=float(b[1]) and int(b[-1])==128
        assert int(p[2])+sum(int(a[-2]) for a in d)==stats[0]
    return events,dict(trace=detail,stats=stats),wall

def measure(path,h,m,seed,sec,passes=None):
    rows=read_h(path,h)
    started=time.time()
    if m=='Sisyphus':
        import qecmethods as qm
        events,info,wall=qm.side(path,seed,seconds=sec,trials=8_000_000)
        assert info['source']==qm.SHASH and info['trials']>0
        events=[v for v in events if v[0]<=sec]
    else:
        events,info,wall=native(path,m,seed,sec,passes)
    weight=verify(events,rows,h,sec)
    if passes is None and sec>=10:assert wall>=sec-.06 and wall<sec+35
    return dict(id=h['id'],sha=h['sha'],method=m,seed=seed,seconds=sec,
                events=events,info=info,weight=weight,started=started,wall=wall)

def technical():
    import qecmethods as qm
    assert digest(Path('qecmethods.py').read_bytes())=='ba65d3e8da3b7967ea843cc30e76aa557d29f642ebbf66b0b94dc66187ef3dee'
    qm.loads()
    path=Path('technical.txt')
    h,b=generate(('cal',600,200,986))
    path.write_bytes(b)
    rows=read_h(path,h)
    # JIT out of the measured budget, before forking. Confirm observer equivalence.
    observed=qm.side(path,7247,trials=2500)
    raw=qm.side(path,7247,trials=2500,raw=True)
    assert verify(observed[0],rows,h,1.e6)==verify(raw[0],rows,h,1.e6)
    assert observed[1]['trials']==raw[1]['trials']
    print('warm',qm.SHASH,observed[1]['trials'],stamp(),flush=True)
    for n,k,idx in [(600,200,986),(1200,600,986)]:
        h,b=generate(('cal',n,k,idx));path.write_bytes(b)
        tests={m:measure(path,h,m,7247,DURATION,96) for m in COMMAND}
        def initial(v):
            return [e[1:] for e,line in zip(v['events'],[q for q in v['info']['trace'] if q.startswith('U ')],strict=True)
                    if line.split()[-1] in ('init','pilot')]
        assert initial(tests['area'])==initial(tests['model']) and initial(tests['area'])
        s=measure(path,h,'Sisyphus',7247,1.3)
        print('technical',n,k,'pilot identical',s['wall'],flush=True)
    print('technical passed',stamp(),flush=True)

def name_for(block,m):
    return block['h']['id']+'_'+str(block['seed'])+'_'+m+'.json.gz'
def check_result(v,block,m,tag):
    h=block['h']
    assert (v['id'],v['sha'],v['seed'],v['seconds'],v['method'],v['freeze'],v['cpu'],v['wave'])==(
            h['id'],h['sha'],block['seed'],DURATION,m,tag,block['cpus'][m],block['wave'])
    assert DURATION-.06<=v['wall']<DURATION+35

def worker(block,m,tag):
    cpu=block['cpus'][m];os.sched_setaffinity(0,{cpu})
    assert os.sched_getaffinity(0)=={cpu}
    h=block['h'];path=Path('H',h['id']+'.txt')
    dest=Path('results',name_for(block,m))
    if dest.exists():
        v=json.loads(gzip.decompress(dest.read_bytes()))
        check_result(v,block,m,tag)
        assert verify(v['events'],read_h(path,h),h,DURATION)==v['weight']
        return
    print('start',stamp(),cpu,block['wave'],dest.name,flush=True)
    v=measure(path,h,m,block['seed'],DURATION)
    v.update(cpu=cpu,wave=block['wave'],freeze=tag)
    check_result(v,block,m,tag)
    tmp=dest.with_suffix('.partial')
    with tmp.open('wb') as f:
        f.write(gzip.compress(json.dumps(v).encode(),compresslevel=3))
        f.flush();os.fsync(f.fileno())
    os.link(tmp,dest);tmp.unlink()
    print('done',stamp(),cpu,block['wave'],dest.name,len(v['events']),round(v['wall'],3),flush=True)

def run():
    plan=json.loads(Path('plan.json').read_bytes());tag=digest(Path('frozen.sha256').read_bytes())
    assert plan['seconds']==DURATION and set(range(30))<=os.sched_getaffinity(0)
    ctx=mp.get_context('fork')
    Path('results').mkdir(exist_ok=True)
    print('begin',stamp(),plan['host'],tag,flush=True)
    for wave in range(10):
        jobs=[(b,m) for b in plan['blocks'] if b['wave']==wave for m in METHODS]
        assert sorted(b['cpus'][m]for b,m in jobs)==list(range(30))
        workers=[ctx.Process(target=worker,args=(b,m,tag)) for b,m in jobs]
        for p in workers:p.start()
        for p in workers:p.join()
        assert all(p.exitcode==0 for p in workers),[p.exitcode for p in workers]
        assert all(Path('results',name_for(b,m)).exists() for b,m in jobs)
        print('wave finished',wave,stamp(),len(list(Path('results').glob('*.json.gz'))),flush=True)
    assert len(list(Path('results').glob('*.json.gz')))==300
    print('finished',300,stamp(),flush=True)
if __name__=='__main__':
    assert sys.argv[1:] in (['run'],['test'])
    technical()
    if sys.argv[1]=='run':run()
