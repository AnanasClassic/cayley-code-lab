"""Independent restarts for the exchange-flow calculation. No hit data here."""
import random,itertools,socket,os,time,json,sys,subprocess
from pathlib import Path
from probe import aff
from exact_run import digest
from recognize import parse,rref
def check(H,S):
    n,h=parse(Path(H).read_text());r=len(rref(h))
    cnt=0
    for y in Path(S).read_text().splitlines():
        v=[int(j)for j in y.split()]
        assert 1<=min(v)<=max(v)<=n and len(set(v))==len(v)
        x=sum(1<<(j-1)for j in v)
        assert all((u&x).bit_count()%2==0 for u in h)
        assert len(rref([u&x for u in h]))==len(v)-1
        assert len(rref([u&~x for u in h]))==r
        cnt+=1
    return cnt
def design():
    jobs=[]
    for idx in range(9):
        for power in (0,25,50,75):
            for rep in range(8):
                jobs.append(("regular",idx,power,rep,120000,720,240))
    for idx in (0,1,5):
        for power in (50,75):
            for rep in range(6):
                jobs.append(("extended",idx,power,rep,600000,1600,600))
    for power in (0,25,50,75):
        for rep in range(20):
            jobs.append(("tiny",0,power,rep,1200,4000,15))
    random.Random(349758).shuffle(jobs)
    return jobs
def run():
    rank,slots,cpu=aff()
    root=Path('results/levels');root.mkdir(exist_ok=True,parents=True)
    inputs=dict(tiny=('tests/smallbasis.txt','tests/smallbasis-word.txt'),regular=('qc/K48.txt','tests/K48-orbits.txt'))
    inputs['extended']=inputs['regular']
    for name,pair in inputs.items():assert check(*pair)==(1 if name=='tiny' else 9)
    for i,job in list(enumerate(design()))[rank::slots]:
        kind,idx,beta,rep,burn,ticks,step=job
        H,S=inputs[kind];path=root/f'{i:04d}.json'
        if path.exists():continue
        seed=i+96812031
        cmd=['build/levels',H,S,str(idx),str(beta*.01),str(seed),str(burn),str(ticks),str(step)]
        t=time.monotonic();p=subprocess.run(cmd,capture_output=True,text=True,timeout=300,check=True)
        wall=time.monotonic()-t
        lines=p.stdout.splitlines();assert len(lines)==(6 if kind=='tiny' else 46)
        record=dict(cmd=cmd,case=job,output=p.stdout,wall=wall,cpu=cpu,slurm=os.getenv("SLURM_JOB_ID"),host=socket.gethostname(),binary=digest(cmd[0]),input=digest(H),targets=digest(S))
        tmp=path.with_suffix('.partial')
        tmp.write_text(json.dumps(record)+'\n');tmp.replace(path)
        print(i,kind,idx,beta,rep,round(wall,4),flush=True)
if __name__=="__main__":run()
