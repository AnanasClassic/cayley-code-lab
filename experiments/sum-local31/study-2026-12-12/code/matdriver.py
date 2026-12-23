"""Standard library timing and witness runner. One process per search."""
from pathlib import Path
import gzip,sys,json,subprocess,os,time,socket,hashlib,random
from prepare import canonical,digest
CLOCK=lambda:time.clock_gettime(time.CLOCK_MONOTONIC)
def run(path,h,m,seed,sec,exe,limit=0):
    raw=Path(path).read_bytes();assert digest(raw)==h['sha256']
    rows=[int(s[::-1],2)for s in raw.splitlines()]
    env={**os.environ}
    if limit:env['VALIDATE']='1'
    else:env.pop('VALIDATE',None)
    events=[];counts=dict(chosen=m);extra=[];S=[]
    started=time.time()
    t=CLOCK()
    p=subprocess.run([exe,str(path),m,str(seed),str(sec),str(t),str(limit)],env=env,capture_output=True,timeout=sec+25,text=True)
    wall=CLOCK()-t
    if p.returncode:raise ValueError((path,exe,m,limit,p.stderr[-500:],p.stdout[-500:]))
    for ln in p.stdout.splitlines():
        x=ln.split()
        if not x:continue
        if x[0]=='W':
            t0=float(x[1]);w=int(x[2]);pos=list(map(int,x[3:]))
            assert t0>0 and t0<=wall+.00001 and 0<w==len(pos)==len(set(pos))and 1<=min(pos)and max(pos)<=h['n']
            mask=sum(1<<(i-1)for i in pos)
            assert all((mask&row).bit_count()%2==0 for row in rows)
            assert not events or (events[-1][0]<=t0 and events[-1][1]>w)
            events.append([t0,w,pos])
        if x[0]=='S':S.append(list(map(int,x[1:-1])))
        if x[0]in ('F','M','T','U','L','B'):extra.append(x)
    assert S and S[-1][0]>0,(path,m,S,extra[-2:])
    counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),S[-1]))
    counts['record']=extra
    assert events and (events[0][0]<sec or limit)
    if not limit and wall<sec*.97:
        best=events[-1][1];covered=0
        for v in rows:covered|=v
        assert best==1 or (best==2 and covered==(1<<h['n'])-1),(path,m,wall,sec,best)
    return dict(method=m,started=started,wall=wall,counts=counts,events=events)
def perform(label,mode='run'):
    H=json.load(open(label+'.json'));a={r['id']:r for r in H}
    d=Path('results',label)
    plan=json.load(open(d/'plan.json'));tasks=plan['groups'];sec=plan['seconds']
    rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
    root=Path(os.environ.get('BINDIR','build'));exe=root/'geosearch'
    main=tasks[0][2]
    if mode=='audit':
        tests=words=0
        for j,h in enumerate(H):
            if j%nt!=rank:continue
            path=Path('inputs',h['id']+'.txt')
            raw=path.read_bytes()
            assert digest(raw)==h['sha256']and canonical(raw)==(h['n'],h['r'],h['rref_sha256'])
            order=sorted(main)
            opts=[order[(j+3)%len(order)]]
            others=[m for m in order if '|m-'in m and '.3.0|'in m]
            if others:opts.append(others[j%len(others)])
            if label=='matlong':opts=order
            for m in dict.fromkeys(opts):
                b=[run(path,h,m,52689071+j,16.,q,15) for q in (exe,root/'scalar')]
                u,v=b;w=lambda r:[x[1:]for x in r['events']]
                assert w(u)==w(v),(h['id'],m,u,v)
                def extract(g):
                    counts=g['counts']
                    out={k:value for k,value in counts.items()if k!='record'}
                    out['record']=[x for x in counts['record']if x[0]=='F'and x[1] in ('packed','geo','m','dirs','nav','grade')]
                    return out
                assert extract(u)==extract(v),(h['id'],m,extract(u),extract(v))
                tests+=1;words+=len(w(u))
        print('matched',rank,'native scalar',tests,'pairs',words,'verified improvements per implementation',flush=True)
        return
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    host=dict(cpu=cpus,rank=rank,slurm=os.environ['SLURM_JOB_ID'],host=socket.gethostname(),
              binaries={'geosearch':digest(exe.read_bytes())})
    for j in range(rank,len(tasks),nt):
        name,seed,order=tasks[j];h=a[name];path=Path('inputs',name+'.txt')
        target=d/f'{j:05}.json.gz'
        if target.exists():
            val=json.loads(gzip.decompress(target.read_bytes()))
            assert (val['name'],val['seed'],[v['method']for v in val['rows']])==(name,seed,order)
            assert host['binaries']==val['binaries']
            continue
        rows=[run(path,h,m,seed,sec,exe)for m in order]
        out=dict(**host,name=name,seed=seed,rows=rows)
        tmp=target.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),compresslevel=5,mtime=0))
        tmp.replace(target)
        print(j,name,seed,*[r['events'][-1][1]for r in rows],flush=True)
if __name__=='__main__':perform(*sys.argv[1:])

