from graph import *
from concurrent.futures import ProcessPoolExecutor
import sys

def tasks(index,pilot=False):
    anchors=[80] if pilot else range(80,100)
    if index=='base':
        for name in SOURCES+list(TRANSFER.values()):
            for a in anchors:
                for method in ['B0','B1','B2']:
                    yield [name,a,method,'-',32,40]
                if name=='QR200':yield [name,a,'raw','historical.pt',32,40]
        return
    source,seed=TRAIN[int(index)]
    for name in [source,TRANSFER[source]]:
        for a in anchors:
            for kind in ['raw','context']:
                for mode in ['warm','walk','td','own']:
                    if pilot:steps=[24] if mode=='warm' else [32]
                    else:steps=[0,2000,8000] if mode=='warm' else [2000,8000,24000]
                    for step in steps:
                        path=OUT/'models'/f'{source}-{seed}'/kind/mode/f'{step}.pt'
                        yield [name,a,kind,str(path),32,40]

def run(task):
    name,a,method,path,width,depth=task
    dest=OUT/'beam'/(key(task)+'.json')
    if dest.exists():
        if json.loads(dest.read_text())['task']!=task:raise ValueError('bad cache')
        return
    start=CLOCK()
    net=None
    prep=0
    if path!='-':
        path=Path(path)
        net=model(method)
        net.load_state_dict(torch.load(path,map_location='cpu',weights_only=True))
        net.eval()
        if path.name=='historical.pt':prep=None
        else:
            info=json.loads(path.with_suffix('.json').read_text())
            prep=info['warm_seconds']+info['seconds']
    result,_=search(name,a,method,width,depth,net,start=start)
    save(dest,dict(task=task,prepare_seconds=prep,job=os.getenv('SLURM_JOB_ID'),**result))

def worker(task):
    return retry(run,task)

if __name__=='__main__':
    pilot=os.getenv('PILOT')=='1'
    plan=list(tasks(sys.argv[1],pilot))
    save(OUT/('beam-'+sys.argv[1]+'.plan'),plan)
    failed=0
    with ProcessPoolExecutor(int(os.getenv('SLURM_CPUS_PER_TASK','1'))) as pool:
        for i,ok in enumerate(pool.map(worker,plan),1):
            failed+=not ok
            if i==1 or i%20==0 or i==len(plan):print(i,len(plan),failed,flush=True)
    if failed:raise SystemExit(1)
