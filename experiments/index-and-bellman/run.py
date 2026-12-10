"""One verified record per independent run. Restart any stage with the same arguments."""
import csv, hashlib, json, os, socket, subprocess, sys, time, traceback
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
OUT = Path(os.getenv('OUT','results'))
OUT.mkdir(exist_ok=True,parents=True)
META = json.loads(Path('meta.json').read_text())
TRAIN = [(f'fresh{i:02}',12001+rep) for rep in range(2) for i in range(4)]
PANEL = [f'fresh{i:02}' for i in range(20)] + ['H-100','H-111','QR200','BZ_23']
STEPS = [0,250,2000,8000,32000]
SECONDS = 10

def save(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,sort_keys=True))
    tmp.replace(path)

@lru_cache(None)
def matrix(name):
    lines=Path('inputs',name+'.txt').read_text().splitlines()
    return len(lines[0]),[int(row[::-1],2) for row in lines]

def verify(name,w,ix):
    n,h=matrix(name)
    if w<1 or len(ix)!=w or len(set(ix))!=w or min(ix)<1 or max(ix)>n:
        raise ValueError('invalid support')
    word=sum(1<<(i-1) for i in ix)
    if any(bin(row&word).count('1')%2 for row in h):
        raise ValueError('invalid syndrome')
    if META[name][2] and w<META[name][1]:
        raise ValueError('below known distance')

def directory(stage,name,seed):
    return OUT/stage/(name+'-'+str(seed))

def key(task):
    return hashlib.sha256(json.dumps(task,sort_keys=True).encode()).hexdigest()[:20]

def execute(task):
    stage,name,seed,method,model,seconds,steps=task
    training=method in ('train','collect')
    folder=directory(stage,name,seed) if training else OUT/stage/key(task)
    folder.mkdir(parents=True,exist_ok=True)
    dest=folder/'result.json'
    if dest.exists():
        old=json.loads(dest.read_text())
        if old['task']!=list(task):raise ValueError('task mismatch')
        for t,w,ix in old['events']:verify(name,w,ix)
        return
    if method=='rwAuto':
        cmd=['./rw','method=1','finH=inputs/'+name+'.mtx','steps=1000000000','wmin=1','wmax=0','threads=1','min_hits=0','seed='+str(seed),'pairs=-1','rw_opt=0','debug=0','outC='+str(folder/'word.nz'),'timeout='+str(seconds)]
    else:
        cmd=['./experiment','inputs/'+name+'.txt',method,str(seed),str(seconds),str(folder if training else model),str(steps)]
    log=folder/('run-%d.log'%time.time_ns())
    with log.open('w') as stream:
        start=time.monotonic()
        subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,check=True,
                       env=dict(os.environ,NIGHT_CLOCK=str(start),OMP_NUM_THREADS='1'),
                       timeout=7200 if training else seconds+180)
    wall=time.monotonic()-start
    events=[]; checkpoints=[]; diagnostic=[]; fixed=None; verification=0
    for line in log.read_text().splitlines():
        a=line.split()
        if not a:continue
        if a[0]=='W':
            t,w,ix=float(a[1]),int(a[2]),list(map(int,a[3:]))
            start=time.monotonic()
            verify(name,w,ix)
            verification+=time.monotonic()-start
            events.append([t+verification,w,ix])
        elif a[0]=='C':
            checkpoints.append([int(a[1]),float(a[2])+verification,float(a[3]),int(a[4]),int(a[5])])
        elif a[0]=='E':
            fixed=[float(a[1]),int(a[2])]
            if not events or fixed[1]!=min(e[1] for e in events):raise ValueError('bad expansion endpoint')
        elif a[0]=='D':diagnostic=list(map(int,a[1:]))
    if training and (not checkpoints or checkpoints[-1][0]!=steps):raise ValueError('missing checkpoint')
    if method in ('hand','net') and fixed is None:raise ValueError('missing 512 expansions')
    best=min(w for t,w,ix in events if training or t<=seconds)
    save(dest,dict(task=task,events=events,checkpoints=checkpoints,diagnostic=diagnostic,
                   fixed=fixed,best=best,wall=wall,verification=verification,host=socket.gethostname(),
                   slurm=os.getenv('SLURM_JOB_ID'),log=str(log)))

def projection_tasks():
    methods=['full:2','stern:4:8','rwAuto','span']
    # Interleave matched controls and prioritize complete matrix/seed panels.
    for q in [2,1,4,8]:
        for bits in [7,3,10]:
            for p in [2,3]:
                methods.append(f'inter:{p}:{bits}:{q}')
                for b in [0,1]:
                    methods.extend(f'{m}:{p}:{bits}:{q}:{b}' for m in ['idx','rand'])
    for method in methods:
        for rep in range(3):
            for name in PANEL:yield ('projection',name,7300+rep,method,'-',SECONDS,0)

def evaluation(stage,index):
    source,seed=TRAIN[index]
    for name in [source,'fresh%02d'%(int(source[-2:])+4)]:
        for rep in range(3):
            start=8300+rep
            if stage=='cpu':
                yield ('eval-cpu',name,start,'hand','-',SECONDS,0)
                yield ('eval-cpu',name,start,'full:2','-',SECONDS,0)
                paths=[directory('train',source,seed)]
            else:
                paths=[directory('gpu',source,seed)/str(width) for width in [64,256]]
            for path in paths:
                for step in (STEPS if stage=='cpu' else STEPS+[128000]):
                    yield ('eval-'+stage,name,start,'net',str(path/(str(step)+'.net')),SECONDS,0)

def jobs(stage,indices):
    if stage=='projection':yield from projection_tasks()
    for i in indices:
        name,seed=TRAIN[i]
        if stage in ('train','collect'):
            yield (stage,name,seed,stage,'-',0,32000 if stage=='train' else 2050)
        elif stage in ('cpu','gpu'):yield from evaluation(stage,i)
    if stage=='cost':
        # One long trace covers every earlier checkpoint and both training seeds.
        budgets={}
        for i in indices:
            name,seed=TRAIN[i]
            path=directory('train',name,seed)/'result.json'
            if not path.exists():continue
            z=json.loads(path.read_text())
            seconds=int(z['checkpoints'][-1][1]+SECONDS)+2
            for target in [name,'fresh%02d'%(int(name[-2:])+4)]:
                budgets[target]=max(seconds,budgets.get(target,0))
        for rep in range(3):
            for target,seconds in sorted(budgets.items()):
                yield ('cost',target,8300+rep,'full:2','-',seconds,0)

def attempt(task):
    for _ in range(2):
        try:
            execute(task)
            return True
        except Exception:
            print(task,traceback.format_exc(),flush=True)
    return False

def main():
    stage=sys.argv[1]
    indices=[int(x) for x in sys.argv[2:]] or list(range(len(TRAIN)))
    tasks=list(dict.fromkeys(jobs(stage,indices)))
    suffix='-'.join(map(str,indices))
    save(OUT/(stage+'-'+suffix+'.plan'),tasks)
    workers=int(os.getenv('SLURM_CPUS_PER_TASK','1'))
    failed=0
    with ThreadPoolExecutor(workers) as pool:
        for i,ok in enumerate(pool.map(attempt,tasks),1):
            failed+=not ok
            if i==1 or i%20==0 or i==len(tasks):print(stage,i,len(tasks),'failed',failed,flush=True)
    if failed:raise SystemExit(1)

if __name__=='__main__':main()
