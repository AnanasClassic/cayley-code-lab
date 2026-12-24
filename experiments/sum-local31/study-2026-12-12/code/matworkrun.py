"""Fixed search work, with per-basis validation and pairwise path checks."""
from matdriver import Path,gzip,sys,json,subprocess,os,time,socket,hashlib,random,run,digest,canonical
def one(label):
    D=Path('results',label);plan=json.load(open(D/'plan.json'));H=json.load(open(label+'.json'))
    R={x['id']:x for x in H};rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
    root=Path(os.environ.get('BINDIR','build'));exe=root/'geosearch'
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    host=dict(cpu=cpus,rank=rank,slurm=os.environ['SLURM_JOB_ID'],host=socket.gethostname(),
        wave=Path(os.environ['CW_PLACE']).name,binaries={'geosearch':digest(exe.read_bytes())})
    tasks=plan['groups'];sec=plan['seconds'];N=plan['rounds']
    names={m:k for k,m in plan['methods'].items()}
    assert len(names)==8
    for j in range(rank,len(tasks),nt):
        name,seed,M=tasks[j];h=R[name];path=Path('inputs',name+'.txt')
        target=D/f'{j:05}.json.gz'
        if target.exists():
            val=json.loads(gzip.decompress(target.read_bytes()))
            assert (val['name'],val['seed'],[v['method']for v in val['rows']])==(name,seed,M)
            assert host['binaries']==val['binaries'];continue
        assert canonical(path.read_bytes())==(h['n'],h['r'],h['rref_sha256'])
        rows=[run(path,h,m,seed,sec,exe,N)for m in M]
        validate(rows,names,N)
        out=dict(**host,name=name,seed=seed,rows=rows)
        tmp=target.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),compresslevel=5,mtime=0))
        tmp.replace(target)
        print(j,name,seed,'verified',len(rows),'trajectories',flush=True)
def validate(rows,names,N):
    A={names[x['method']]:x for x in rows}
    assert len(A)==len(names)==len(rows)
    def tag(z,name):
        a=[v[2:]for v in z['counts']['record']if v[:2]==['F',name]]
        assert len(a)==1,(name,z['method'])
        return a[0]
    for r in rows:
        L=r['counts'];events=r['events'];m=r['method']
        assert L['bases']==N and tag(r,'route')[0]==m.split('|')[1]
        assert int(tag(r,'laws')[3])==N//1024
        U=[z for z in L['record']if z[0]=='U']
        assert len(events)==len(U)
        prev_t=prev_q=prev_step=-1
        for (t,w,S),u in zip(events,U):
            assert [float(u[1]),int(u[2])]==[t,w]
            step=int(u[4]);q=int(u[5])
            assert t>=prev_t and prev_q<q<=L['checks']and prev_step<=step<=N
            prev_t=t;prev_q=q;prev_step=step
    for field in ('inserts','queries','quick'):
        assert len({r['counts'][field]for r in rows})==1
    same=['support','identity','independent','local','arbitrary']
    assert len({tag(A[x],'packed')[2]for x in same})==len({tag(A[x],'m')[0] for x in same})==1
    for f in ('swaps','bases'):
        assert len({A[x]['counts'][f]for x in same})==1
    if N>=1024:assert int(tag(A['support'],'m')[0])!=0
    def track(r):
        return ([x[1:]for x in r['events']],[v[2:]for v in r['counts']['record']if v[0]=='U'],
                tag(r,'m'),tag(r,'packed'),tag(r,'grade'),r['counts']['checks'])
    assert track(A['support'])==track(A['identity'])
if __name__=='__main__':one(sys.argv[1])
