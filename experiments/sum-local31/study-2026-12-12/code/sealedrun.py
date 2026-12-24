"""Stop only on a finished block; keep atomic method checkpoints for preemptions."""
import qpanel as qp
from qpanel import *
native_once=qp.native
def restart_rw(bindir,path,spec,m,seed,sec):
    if m not in RW:return native_once(bindir,path,spec,m,seed,sec)
    start=now();events=[];detail=[]
    for epoch in range(500):
        offset=now()-start;left=sec-offset
        if left<=.003:break
        e,c,t=native_once(bindir,path,spec,m,seed+1000003*epoch,left)
        for u,w,s in e:
            if not events or w<events[-1][1]:events.append([u+offset,w,s])
        detail.append(c)
        if events and events[-1][1]<=1:break
        if now()-start>=sec-.2:break
        assert t>1.,(m,path,epoch,t)
    return events,dict(epochs=detail),now()-start
qp.native=restart_rw
def write(p,x):
    tmp=p.with_suffix('.tmp'+str(os.getpid()))
    tmp.write_bytes(gzip.compress(json.dumps(x,separators=(',',':')).encode(),compresslevel=5))
    tmp.replace(p)
def worker(label):
    import qwarm
    d,plan,meta=getplan(label)
    rank=int(os.environ['SLURM_PROCID']);nt=int(os.environ['SLURM_NTASKS'])
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    root=P(os.environ['BINDIR'])
    binaries={p:digest((root/p).read_bytes())for p in ['geosearch','modelwide','wide','rw']}
    t0=now();info=qwarm.check(P('inputs/H-102.txt'))
    print('warm',rank,cpus,round(now()-t0,3),flush=True)
    base=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.environ['SLURM_JOB_ID'],
       allocation=root.name,tasks=nt,binaries=binaries,warmup_info=info,plan_sha=digest((d/'plan.json').read_bytes()))
    cache=d/'checkpoints';cache.mkdir(exist_ok=True)
    for j in range(rank,len(plan['groups']),nt):
        i,seed,order=plan['groups'][j];h=meta[i];path=P(plan['input'],i+'.txt')
        target=d/f'{j:05d}.json.gz'
        if target.exists():
            u=json.load(gzip.open(target))
            assert (u['name'],u['seed'],[x['method']for x in u['rows']])==(i,seed,order)
            assert u['plan_sha']==base['plan_sha']
            continue
        rows=[]
        for k,m in enumerate(order):
            p=cache/f'{j:05d}-{k:02d}.json.gz'
            if p.exists():
                z=json.loads(gzip.decompress(p.read_bytes()))
                assert (z['name'],z['seed'],z['method'],z['placement']['plan_sha'])==(i,seed,m,base['plan_sha'])
                verify(h,path.read_bytes(),z['events'],z['wall'])
            else:
                z=run(path,h,seed,m,plan,root)
                z.update(placement=base,name=i,seed=seed)
                write(p,z)
            rows.append(z)
            print('progress',j,k,flush=True)
        write(target,dict(**base,name=i,seed=seed,rows=rows))
        print('complete',j,rank,len(rows),flush=True)
if __name__=='__main__':worker(sys.argv[1])
