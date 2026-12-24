"""One execution of each proof algorithm on the same thread for each H."""
from certarena import one,preparepy
from qpanel import *
def run(label):
    D=P('results',label);pl=json.load(open(D/'plan.json'))
    rows=json.load(open(pl['source']+'.json'));a={r['id']:r for r in rows}
    assert len(rows)==len(a)==len({r['rref_sha256']for r in rows})
    assert {g[0]for g in pl['groups']}==set(a)
    nt=int(os.environ.get("SLURM_NTASKS",1))
    rank=int(os.environ.get("SLURM_PROCID",0))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    root=P(os.environ['BINDIR'])
    binaries={p:digest((root/p).read_bytes())for p in ['geosearch','chainmeet','sat','bz','bzvec','mw','rw']}
    t0=now();info=preparepy()
    print('warm',rank,cpus,round(now()-t0,3),info,flush=True)
    spec=pl['methods']['local'];budget=pl['seconds']
    base=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.environ['SLURM_JOB_ID'],
       allocation=root.name,tasks=nt,binaries=binaries,warmup_info=info,plan_sha=digest((D/'plan.json').read_bytes()))
    for j in range(rank,len(pl['groups']),nt):
        i,seed,order=pl['groups'][j];h=a[i];path=P(pl['input'],i+'.txt')
        target=D/f'{j:05d}.json.gz'
        if target.exists():
            u=json.load(gzip.open(target))
            assert (u['name'],u['seed'],[x['method']for x in u['rows']])==(i,seed,order)
            assert u['plan_sha']==base['plan_sha']
            continue
        data=path.read_bytes()
        assert digest(data)==h['sha256'] and canonical(data)==(h['n'],h['n']-h['k'],h['rref_sha256'])
        market(path,data)
        u=[]
        for m in order:
            assert sorted(os.sched_getaffinity(0))==cpus
            start=time.time()
            v=one(path,h,m,root,budget,seed,spec)
            v['started']=start
            u.append(v)
            print('run',j,i,m,v['term'],v['weight'],v['lower'],v['upper'],round(v['wall'],2),flush=True)
        out=dict(**base,name=i,seed=seed,rows=u)
        tmp=target.with_suffix('.tmp'+str(os.getpid()));tmp.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),compresslevel=5));tmp.replace(target)
        print('complete',j,i,rank,len(u),flush=True)
if __name__=="__main__":run(sys.argv[1])
