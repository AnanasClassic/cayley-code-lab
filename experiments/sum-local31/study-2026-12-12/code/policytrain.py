"""Matched-compute policy search using mirrored Gaussian perturbations and terminal returns.
C++ receives H, a seed, a budget and a policy. It never sees H's label or measured quality.
Python stdlib only. Replaying a saved training step uses no random wall clock comparisons.
"""
import os,time,math,random,json,sys,subprocess,gzip,socket,collections,statistics,hashlib
from pathlib import Path
from launch import META,clock,digest,save,parse,verify,matrix
ROOT=Path("results/poltrain")
DIMS={'P':4,'L':4,'S':4,'T':9,'N':42}
POLICIES=[x+str(z)for z in (0,1)for x in DIMS]
def metadata():
    obj=[v for year in ('energetic','levelwork')for v in json.load(open(year+'.json'))]
    META.update({v['id']:v for v in obj})
    return obj
def plan():
    rows=metadata()
    assert len(rows)==len(set(v['rref_sha256']for v in rows))==390
    held=[v['id']for v in rows if int(v['id'][-3:])%3==2]
    train=[v['id']for v in rows if v['id']not in set(held)]
    groups=collections.defaultdict(list)
    for h in train:groups[META[h]['family']].append(h)
    assert len(groups)==10 and len(held)==130 and len(train)==260 and all(len(q)==26 for q in groups.values())
    tables=[]
    for epoch in range(24):
        rng=random.Random(652170000+epoch)
        batch=sum([rng.sample(v,2)for v in groups.values()],[])
        rng.shuffle(batch)
        tables.append([[h,rng.randint(10000000,990000000)]for h in batch])
    rng=random.Random(359044)
    valid=[[h,rng.randint(10000000,990000000)]for h in held];rng.shuffle(valid)
    out=dict(epochs=24,train=train,batches=tables,valid=valid,budget=.4,eval_budget=.85,
             population=16,checkpoint=[0,4,8,12,16,20,24],models=POLICIES,dimensions=DIMS)
    ROOT.mkdir(exist_ok=True,parents=True);path=ROOT/'plan.json'
    if path.exists():assert out==json.load(path.open())
    save(path,out)
    print('training and validation',len(train),len(held),'evaluations',24*20*16*10+7*130*10,digest(path))
def init(center):
    if center[0]!='N':return [0.]*DIMS[center[0]]
    rng=random.Random(1727771+int(center[1]))
    return [(rng.gauss(0,1) if i<40 and i%10!=9 else 0.)for i in range(42)]
def sigma(i,key):
    return (.43 if key[0]=='N'else .77)*(.94**i)
def population(i,key,mu):
    rng=random.Random(1227133+i+481*POLICIES.index(key))
    cat=[]
    for j in range(8):
        v=[rng.gauss(0,1)*sigma(i,key) for a in mu]
        for s in (-1,1):cat.append([max(-5.,min(5.,a+s*b))for a,b in zip(mu,v)])
    return cat
def policy_epochs(i,means):
    return {f'{key}.{j:02d}':params for key in POLICIES for j,params in enumerate(population(i,key,means[key]))}
def advance(i,means,model,returns):
    result={};journal={}
    for key in POLICIES:
        names=sorted(x for x in model if x.startswith(key+'.'))
        assert len(names)==16
        rank=sorted(names,key=lambda x:(returns[x][0],returns[x][1],x))
        score={x:max(0.,math.log(8.5/(j+1)))for j,x in enumerate(rank)}
        # Identical returns receive identical weights.
        ties=collections.defaultdict(list)
        for x in rank:ties[tuple(returns[x])].append(x)
        for group in ties.values():
            w=sum(score[x]for x in group)/len(group)
            for x in group:score[x]=w
        z=sum(score.values())
        target=[sum(score[x]*model[x][j]for x in rank)/z for j in range(len(means[key]))]
        result[key]=[.22*a+.78*b for a,b in zip(means[key],target)]
        journal[key]=[rank[0],returns[rank[0]],statistics.mean(returns[x][0]for x in rank)]
    return result,journal
def encode(model,vec):
    return model[0]+' '+str(len(vec))+' '+' '.join(str(x)for x in vec)+'\n'
def trial(h,seed,key,params,seconds,rule='hit',rounds=0,validate=False,legacy=None):
    cmd=[str(Path(os.getenv('BINDIR','build'),'policy')),'inputs/'+h+'.txt',
         rule+'-'+(legacy or 'policy'),str(seed),str(seconds)]
    text=encode(key,params)
    env={**os.environ,'QUOTA_WALL':'1'}
    if validate:env['VALIDATE']='1'
    t=clock()
    p=subprocess.run(cmd+[str(t),str(rounds)],input=text,env=env,capture_output=True,text=True,timeout=seconds+100.)
    wall=clock()-t
    if p.returncode:raise ValueError((cmd,p.returncode,p.stderr[-400:],text,p.stdout[-300:]))
    events=parse(p.stdout);verify(h,events)
    assert events
    lines=[x.split()for x in p.stdout.splitlines()]
    stats=list(map(int,next(x[1:-1]for x in lines if x[0]=='S')))
    moves=list(map(int,next(x[1:]for x in lines if x[0]=='B')))
    assert stats[0]>0
    values=[t[1:]for t in lines if t[0]=='U']
    assert len(values)==len(events)
    packed=[]
    for (elapsed,w,indices),c in zip(events,values):
        assert elapsed==float(c[0])and w==int(c[1])
        packed.append([elapsed,w,format(sum(1<<(j-1)for j in indices),'x'),int(c[3]),int(c[4])])
    if not rounds:assert wall>=seconds*.97
    return dict(ev=packed,wall=wall,counters=stats,moves=moves)
def qa():
    rows=metadata()
    for h in [x['id']for x in rows[::39]]:
        for kind in ('hit','all','common'):
            def evidence(key,vec,legacy=None):
                a=trial(h,945018,key,vec,0.,kind,22,True,legacy)
                return a['moves'],a['counters'],[e[1:]for e in a['ev']]
            base=evidence('L',[],'log')
            rich=evidence('P',[],'rich')
            for key in POLICIES[:5]:
                x=evidence(key,init(key))
                if key!='S0':assert x==(rich if key=='P0'else base),(key,h)
                _=evidence(key,population(0,key,init(key))[0])
    print('10 H times three pair rules, 360 validity and exact trajectory tests',flush=True)
def bind(cores):
    global cpu
    cpu=cores.get(timeout=40)
    os.sched_setaffinity(0,{cpu})
    assert os.sched_getaffinity(0)=={cpu}
    metadata()
def one(args):
    h,seed,tag,model,cap=args
    matrix(h)
    order=list(model);random.Random(seed^3196821).shuffle(order)
    out={}
    for k in order:out[k]=trial(h,seed,k,model[k],cap)
    return dict(name=h,seed=seed,group=tag,cpu=cpu,order=order,trials=out)
def score(results,models,cap):
    values=collections.defaultdict(list)
    for entry in results:
        h=entry['name'];n=META[h]['n']
        assert set(entry['trials'])==set(models)
        for key,row in entry['trials'].items():
            data=row['ev']
            def get(t):return min([e[1]for e in data if e[0]<=t]+[n+1])
            final=get(cap);assert final<=n
            values[key].append((100*final/n,100*get(.4*cap)/n))
    return {k:[statistics.mean(c)for c in zip(*v)]for k,v in values.items()}
def loadz(file):return json.loads(gzip.decompress(Path(file).read_bytes()))
def storez(file,raw):
    f=Path(file);a=f.with_suffix('.tmp')
    a.write_bytes(gzip.compress(json.dumps(raw,separators=(',',':')).encode(),compresslevel=3))
    a.replace(f)
def validate_context(batch,tag,models,cap):
    return [(h,s,tag,models,cap)for h,s in batch]
def run():
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    metadata();p=json.load(open(ROOT/'plan.json'))
    cpus=sorted(os.sched_getaffinity(0));requested=int(os.environ['SLURM_CPUS_PER_TASK'])
    assert len(cpus)>=requested and requested==20,cpus
    cpus=cpus[:requested]
    owner=dict(slurm=os.environ['SLURM_JOB_ID'],host=socket.gethostname(),cpus=cpus,
               sha=digest(Path(os.environ["BINDIR"],"policy")))
    print('placement',owner,flush=True)
    ctx=mp.get_context('fork')
    available=ctx.Queue()
    for c in cpus:available.put(c)
    means={k:init(k)for k in p['models']}
    selected={};begin=clock()
    with ProcessPoolExecutor(len(cpus),mp_context=ctx,initializer=bind,initargs=(available,))as pool:
        for i,batch in enumerate(p['batches']):
            if i in p['checkpoint']:selected.update({f'{k}.{i:02d}':v for k,v in means.items()})
            pop=policy_epochs(i,means);f=ROOT/f'train{i:02d}.json.gz'
            if not f.exists():
                trials=list(pool.map(one,validate_context(batch,'train-%d'%i,pop,p['budget'])))
                assert len({q['cpu']for q in trials})==len(batch)
                storez(f,dict(owner=owner,means=means,pop=pop,trials=trials))
            else:
                record=loadz(f)
                assert record['means']==means and record['pop']==pop
                trials=record['trials']
            returns=score(trials,pop,p['budget'])
            means,journal=advance(i,means,pop,returns)
            print('train',i,round(clock()-begin,3),[round(x[1][0],3)for x in journal.values()],flush=True)
        selected.update({f'{k}.{p["epochs"]:02d}':v for k,v in means.items()})
        assert len(selected)==70
        save(ROOT/'models.json',selected)
        valid=p['valid']
        for j in range(0,len(valid),20):
            f=ROOT/f'val{j:03d}.json.gz'
            if f.exists():continue
            tr=list(pool.map(one,validate_context(valid[j:j+20],'valid',selected,p['eval_budget'])))
            assert len({q['cpu']for q in tr})==len(tr)
            storez(f,dict(owner=owner,trials=tr))
            print('valid',j,round(clock()-begin,3),flush=True)
    print('completed',clock()-begin)
if __name__=='__main__': {'plan':plan,'qa':qa,'run':run}[sys.argv[1]]()
