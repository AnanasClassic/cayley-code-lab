from common3 import *
import subprocess
from concurrent.futures import ThreadPoolExecutor

LARGE=[f'fresh{i:02}' for i in range(12)]+['QR200','H-100','H-111','BZ_23']
SMALL=[f'tiny{i:02}' for i in range(12)]+['CT_16','CT_25','CT_28','AJ_04']

def prepare():
    for i,name in enumerate(SMALL[:12]):
        rng=random.Random(74100+i)
        rows=['0'*j+'1'+'0'*(29-j)+format(rng.getrandbits(18),'018b') for j in range(30)]
        Path('inputs',name+'.txt').write_text('\n'.join(rows)+'\n')

def tasks(stage):
    learned=stage.startswith('rank-')
    small=stage in ('audit','rank-audit')
    names=SMALL if small else LARGE
    seconds,cap,reps=(0,8,8) if small else (5,16,3)
    configs=[] if small else [('full',p,0,0) for p in range(2,7)]+[('stern',4,0,0),('rwAuto',2,0,0)]
    for width,q in [(7,4),(3,4),(10,4),(10,1),(10,8),(12,4)]:
        for p in range(2,7):
            for rule in ['soft','fixed','hard0','hard1','random']:
                configs.append((rule,p,width,q))
    if learned:
        configs=[(rule,p,width,4) for p in range(2,7) for width in [7,10] for rule in ['global','order','basic','basic-order']]
    for rule,p,width,q in configs:
        for rep in range(reps):
            for name in names:
                yield [stage,name,rule,p,width,q,17100+rep,seconds,cap]

def run(task):
    stage,name,rule,p,width,q,seed,seconds,cap=task
    dest=OUT/stage/(key(task)+'.json')
    if dest.exists():
        if json.loads(dest.read_text())['task']!=task:raise ValueError('wrong cache')
        return
    if rule=='rwAuto':
        cmd=['./rw','method=1','finH=inputs/'+name+'.mtx','steps=1000000000','wmin=1','wmax=0','threads=1','min_hits=0','seed='+str(seed),'pairs=-1','rw_opt=0','debug=0','outC='+str(dest.with_suffix('.nz')),'timeout='+str(seconds)]
    else:
        cmd=['./ranked' if stage.startswith('rank-') else './projection','inputs/'+name+'.txt',rule,*map(str,[p,width,q,seed,seconds,cap])]
    start=time.monotonic()
    log=subprocess.check_output(cmd,text=True,env=dict(os.environ,NIGHT_CLOCK=str(start),OMP_NUM_THREADS='1'),timeout=seconds+30)
    record=dict(task=task,wall=time.monotonic()-start,events=[],job=os.getenv('SLURM_JOB_ID'))
    cost=0
    for a in map(str.split,log.splitlines()):
        if not a:continue
        if a[0]=='W':
            ix=list(map(int,a[3:]))
            t=time.monotonic()
            if verify(name,ix)!=int(a[2]):raise ValueError('wrong weight')
            cost+=time.monotonic()-t
            record['events'].append([float(a[1])+cost,ix])
        if a[0]=='P':
            ix=list(map(int,a[2:]))
            if verify(name,ix)!=int(a[1]):raise ValueError('wrong p weight')
            record['order_word']=ix
        if a[0]=='I':record['initial']=int(a[1])
        if a[0]=='D':record['counts']=list(map(int,a[1:]))
        if a[0]=='A':
            truth,order_truth,span,order_span,eligible,kept,k=map(int,a[1:])
            if name in META and META[name][2] and truth!=META[name][1]:raise ValueError('oracle')
            if span<truth or order_span<order_truth:raise ValueError('subset oracle')
            record['audit']=dict(truth=truth,order_truth=order_truth,span=span,order_span=order_span,eligible=eligible,kept=kept,k=k)
    record['best']=min(len(ix) for t,ix in record['events'] if not seconds or t<=seconds)
    save(dest,record)

if __name__=='__main__':
    import sys
    stage=sys.argv[1]
    if stage=='prepare':
        prepare()
        raise SystemExit
    plan=list(tasks(stage))
    (OUT/stage).mkdir(exist_ok=True)
    save(OUT/(stage+'.plan'),plan)
    failed=0
    with ThreadPoolExecutor(int(os.getenv('SLURM_CPUS_PER_TASK','1'))) as pool:
        for i,ok in enumerate(pool.map(lambda task:retry(run,task),plan),1):
            failed+=not ok
            if i==1 or i%100==0 or i==len(plan):print(stage,i,len(plan),failed,flush=True)
    if failed:raise SystemExit(1)
