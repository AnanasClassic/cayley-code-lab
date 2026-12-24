from pathlib import Path
import os,json,subprocess,sys,socket,time,gzip
from check import META,verify,parse
from launch import digest,clock
def run():
    label=sys.argv[1]
    d=json.load(open(label+'.json'));META.update({v['id']:v for v in d})
    base=Path('results',label);plan=json.load(open(base/'plan.json'))
    B=Path(os.environ['BINDIR'],'basisprobe')
    rank=int(os.environ.get("SLURM_PROCID","0"));tasks=int(os.environ.get("SLURM_NTASKS","1"))
    slots=sorted(os.sched_getaffinity(0));assert len(slots)==1
    host=dict(cpu=slots,host=socket.gethostname(),rank=rank,slurm=os.getenv('SLURM_JOB_ID'),binaries={'basisprobe':digest(B)})
    for j in range(rank,len(plan['groups']),tasks):
        h,seed,M=plan['groups'][j];f=base/f'{j:05d}.json.gz'
        if f.exists():
            u=json.loads(gzip.decompress(f.read_bytes()));assert (h,seed,M)==(u['name'],u['seed'],[v['method']for v in u['rows']])
            for v in u['rows']:verify(h,v['events'])
            continue
        file=Path('inputs',h+'.txt');rows=[]
        for m in M:
            file.read_bytes();s=time.time();t0=clock()
            p=subprocess.run([str(B),str(file),*m.split('-'),str(seed),str(plan['rounds']),str(t0),'0'],capture_output=True,timeout=185,text=True)
            wall=clock()-t0
            if p.returncode:raise ValueError((h,m,p.stderr[-500:],p.stdout[-500:]))
            events=parse(p.stdout);verify(h,events);assert events
            lines=[t.split()for t in p.stdout.splitlines()]
            counts=dict(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),
                    map(int,next(t[1:-1]for t in lines if t[0]=='S'))))
            counts.update(record=[z for z in lines if z[0]in ['F','U']])
            rows.append(dict(method=m,started=s,counts=counts,wall=wall,events=events))
        obj=dict(**host,name=h,seed=seed,rows=rows)
        t=f.with_suffix('.tmp');t.write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),compresslevel=5));t.replace(f)
        print(j,h,seed,*(x['events'][-1][1] for x in rows),flush=True)
if __name__=="__main__":run()
