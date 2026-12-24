"""Run independent complete searches. A file is accepted only after solver exit 0."""
from pathlib import Path
import os,json,hashlib,time,resource,socket,subprocess,sys,random
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main(label='cycles',executable='build/cycles'):
    entries=json.loads(Path('qc/manifest.json').read_text())
    if label.startswith("kasai3"):
        entries=[a for a in json.loads(Path("qc/extra.json").read_text())if a['name'].startswith("K3")]
    rank=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else []
    if os.getenv("SLURM_JOB_ID"):
        if len(cpus)==n:
            os.sched_setaffinity(0,{cpus[rank]});cpus=sorted(os.sched_getaffinity(0))
        assert len(cpus)==1,cpus
    dest=Path('results',label);dest.mkdir(exist_ok=True,parents=True)
    jobs=[(a,b) for a in entries for b in ("012","120","201")]
    if len(sys.argv)>3:jobs=[(a,b) for a,b in jobs if a["name"] in sys.argv[3:]]
    jobs.sort(key=lambda t:-t[0]['z'])
    for a,b in jobs[rank::n]:
        name=a['name'];f=Path('qc',name+'.txt')
        target=dest/(name+'-'+b+'.json')
        if target.is_file():continue
        assert digest(f)==a['sha256']
        cmd=[executable,str(f),b,'24']
        t=time.monotonic()
        if executable.endswith('/large'):
            progress=Path('logs',name+'-'+b+'.part')
            with progress.open('w')as f0:
                p=subprocess.run(cmd,stdout=f0,stderr=subprocess.PIPE,text=True,timeout=int(os.getenv('MAX_EXACT','14400')))
            p.stdout=progress.read_text()
        else:p=subprocess.run(cmd,capture_output=True,text=True,timeout=int(os.getenv('MAX_EXACT','14400')))
        wall=time.monotonic()-t
        if p.returncode!=0 or not p.stdout.splitlines()[-1].startswith('ALL '):raise RuntimeError((cmd,p.returncode,p.stderr,p.stdout[-500:]))
        result=dict(name=name,order=b,cmd=cmd,output=p.stdout,wall=wall,binary=digest(executable),rank=rank,cpu=cpus,job=os.getenv('SLURM_JOB_ID'),host=socket.gethostname(),input=digest(f),peak_so_far=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        target.write_text(json.dumps(result)+'\n')
        print(name,b,p.stdout.splitlines()[-1],round(wall,4),flush=True)
if __name__=='__main__':main(*sys.argv[1:3])
