"""Paired, fresh Linux trajectories of the GAP method and Gurobi from the public study."""
from qpanel import *
import pairedmac as a, gapopen as b
def prep():
    gp,env=a.getg();a.warm(gp,env)
    p=P('ghcheck/H/CT_5.txt');h=dict(n=5,k=0,id='CT_5',sha256=digest(p.read_bytes()))
    n,r,v=canonical(p.read_bytes());h.update(k=n-r)
    x=b.calc(p,h,30.)
    assert x['term']=='proved'and x['counts']['final']==2 and x['events'][-1][1]==2,x
    return gp,env
def compare(label):
    D=P('results',label);pl=json.load(open(D/'plan.json'))
    info={h['id']:h for h in json.load(open(pl['source']+'.json'))}
    root=P(os.environ['BINDIR'])
    assert len(info)==192 and set(info)=={g[0]for g in pl['groups']}
    nt=int(os.environ['SLURM_NTASKS']);rank=int(os.environ['SLURM_PROCID']);cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    binaries={p:digest(f.read_bytes())for p,f in [('geosearch',root/'geosearch'),('gap',b.GAP),('guava',b.SRC)]}
    gp,env=prep()
    print('warm',rank,cpus,flush=True)
    spec=pl['methods']['local'];budget=pl['seconds']
    base=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.environ['SLURM_JOB_ID'],
       allocation=root.name,tasks=nt,binaries=binaries,plan_sha=digest((D/'plan.json').read_bytes()))
    for j in range(rank,len(pl['groups']),nt):
        i,seed,order=pl['groups'][j];h=info[i];path=P(pl['input'],i+'.txt')
        target=D/f'{j:05d}.json.gz'
        if target.exists():
            u=json.load(gzip.open(target))
            assert (u['name'],u['seed'],[x['method']for x in u['rows']])==(i,seed,order)
            assert u['plan_sha']==base['plan_sha']
            continue
        data=path.read_bytes()
        assert digest(data)==h['sha256'] and canonical(data)==(h['n'],h['n']-h['k'],h['rref_sha256'])
        u=[]
        for m in order:
            assert sorted(os.sched_getaffinity(0))==cpus
            path.read_bytes();start=time.time()
            if m=='Gurobi':v=a.grb(gp,env,path,h,budget)
            elif m=='GUAVA':v=b.calc(path,h,budget)
            else:
                assert m=='local'
                e,c,t=native(root,path,spec,m,seed,budget)
                v=dict(method=m,wall=t,events=e,counts=c,term='search',proof_time=None)
            verify(h,data,v['events'],v['wall'])
            weights=[x[1]for x in v['events']if x[0]<=budget]
            v.update(started=start,weight=weights[-1]if weights else None)
            u.append(v)
            print('run',j,i,m,v['term'],v['weight'],round(v['wall'],2),flush=True)
        out=dict(**base,name=i,seed=seed,rows=u)
        tmp=target.with_suffix('.tmp'+str(os.getpid()));tmp.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),compresslevel=5));tmp.replace(target)
        print('complete',j,i,rank,len(u),flush=True)
    env.dispose()
if __name__=="__main__":compare(sys.argv[1])
