"""One complete trajectory per timed method, grouped by (H, seed)."""
import argparse,json,os,sys,socket,time,subprocess,random,hashlib
from pathlib import Path
from check import META, matrix, verify, parse
OLD={'dumer4','packed12','stern12','shift5-8','packed14','native-pair4','native-pair12','delta','stern'}
Q={'QDistRndMW','QDistEvol'}
def clock():return time.clock_gettime(time.CLOCK_MONOTONIC)
def digest(file):return hashlib.sha256(Path(file).read_bytes()).hexdigest()
def save(p,obj):
    tmp=p.with_suffix('.tmp'+str(os.getpid()));tmp.write_text(json.dumps(obj,separators=(',',':'))+'\n');tmp.replace(p)
def make(label,names,seeds,methods,budget,seed,rounds=0):
    dest=Path('results',label);dest.mkdir(exist_ok=True,parents=True)
    rand=random.Random(seed)
    tasks=[(h,i) for h in names for i in seeds];rand.shuffle(tasks)
    groups=[[h,i,rand.sample(methods,len(methods))] for h,i in tasks]
    p=dest/'plan.json';obj=dict(groups=groups,seconds=budget,rounds=rounds,shuffle_seed=seed)
    if p.exists() and json.loads(p.read_bytes())!=obj:raise ValueError(p)
    save(p,obj)
    print(label,len(tasks),'pairs',len(tasks)*len(methods),'trajectories',digest(p))
def native(name,seed,m,seconds,rounds):
    path=Path('inputs',name+'.txt')
    a='build/historical' if m in OLD else 'build/search'
    if m[:2] in ('sa','sb','sc','sd','st') and m not in OLD:a='build/sweep'
    if m.startswith('z_'):a='build/scalar';m=m[2:]
    if m.startswith('x'):a='build/expert'
    if m.startswith('rw'):
        a='build/rw';pairs={'rw1':1,'rwAuto':-1,'rw0':0,'rw5':5}[m]
        cmd=[a,'method=1','finH='+str(path.with_suffix('.mtx')),'steps=1000000000','wmin=1','wmax=0','threads=1','min_hits=0',f'seed={seed}',f'pairs={pairs}','rw_opt=-1','debug=0',f'timeout={seconds}']
    else:cmd=[a,str(path),m,str(seed),str(seconds)]
    env=dict(os.environ)
    start=clock();env['STUDY_CLOCK']=str(start)
    if a!='build/rw':
        cmd.append(str(start))
        if rounds:cmd.append(str(rounds))
    out=subprocess.run(cmd,capture_output=True,env=env,timeout=seconds+15,text=True)
    wall=clock()-start
    if out.returncode:raise ValueError((cmd,out.returncode,out.stdout[-600:],out.stderr))
    s=out.stdout;ev=parse(s);counts={}
    for l in s.splitlines():
        p=l.split()
        if not p:continue
        if p[0]=='D':
            keys='bases swaps checks pair_checks collisions skipped changed windows count2 count3 count4 order'.split()
            counts.update(zip(keys,map(int,p[1:])))
        if p[0]=='S' and a not in ['build/historical','build/rw']:
            keys='bases swaps checks inserts queries quick seen count1 count2 count4'.split()
            counts.update(zip(keys,map(int,p[1:-1])))
        if p[0]=='T':counts.setdefault('extra',[]).append(p[1:])
        if p[0]=='L':counts['learn']=list(map(float,p[1:]))
        if p[0]=='M':counts.setdefault('models',[]).append(l)
        if p[0]=='U':counts.setdefault('records',[]).append(p[1:])
        if p[0]=='F':counts.setdefault('features',[]).append(l)
    if a=='build/rw':
        counts['last']=s.splitlines()[-1]
    elif not counts.get('bases'):raise ValueError(cmd)
    if out.stderr:counts['stderr']=out.stderr[:600]
    return ev,counts,wall
def run(label):
    dest=Path('results',label)
    plan=json.loads((dest/'plan.json').read_bytes())
    rank=int(os.environ.get('SLURM_PROCID',0));n=int(os.environ.get('SLURM_NTASKS',1))
    cpus=[]
    if hasattr(os,'sched_getaffinity'):
        cpus=sorted(os.sched_getaffinity(0))
        if len(cpus)==n:os.sched_setaffinity(0,{cpus[rank]})
        cpus=sorted(os.sched_getaffinity(0))
        if 'SLURM_PROCID' in os.environ:assert len(cpus)==1
    group=plan['groups'][rank::n];sec=plan['seconds'];rounds=plan['rounds']
    binaries={k:digest('build/'+k) for k in ['search','historical','rw','sweep','scalar','expert'] if Path('build',k).is_file()}
    host=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.getenv('SLURM_JOB_ID'),binaries=binaries)
    if any(set(ms)&Q for _,_,ms in group):
        t=clock()
        import qdist
        qdist.equivalence(Path('inputs/small001.txt'))
        host['qdist_warmup']=clock()-t
    for name,i,methods in group:
        matrix(name)
        for m in methods:
            p=dest/f'{name}_{i}_{m}.json'
            if p.exists():
                z=json.loads(p.read_bytes())
                assert (z['name'],z['seed'],z['method'])==(name,i,m)
                verify(name,z['events'])
                continue
            matrix(name)
            if m.startswith("rw"):Path("inputs",name+".mtx").read_bytes()
            else:Path("inputs",name+".txt").read_bytes()
            t0=time.time()
            if m in Q:ev,counts,wall=qdist.run(Path('inputs',name+'.txt'),m,i,sec)
            else:ev,counts,wall=native(name,i,m,sec,rounds)
            verify(name,ev)
            assert ev and ev[0][0]<sec and (wall>=sec*.97 or m=='diag' or rounds or ev[-1][1]==1),(name,i,m,ev[-1:],wall)
            if rounds and not m.startswith('rw'):assert counts['bases']==rounds
            save(p,dict(**host,name=name,seed=i,method=m,wall=wall,started=t0,counts=counts,events=ev))
            print(name,i,m,ev[-1][1],round(wall,4),counts.get('bases'),flush=True)
if __name__=='__main__':run(sys.argv[1])
