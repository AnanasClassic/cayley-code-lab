import os,subprocess,sys,time,json
from pathlib import Path
bd=Path(sys.argv[1]);o=Path("logs")
plan=[(a,m)for a in [174,159,172,111,152]for m in ('gap','step')]
proc=int(os.getenv("SLURM_PROCID",0));nt=int(os.getenv("SLURM_NTASKS",1))
for n,m in plan[proc::nt]:
    v=Path("inputs",f"kumar{n}.series").read_text()
    _,k,W,*_=map(int,v.split())
    c=[str(bd/'gapseries')]if m=='gap'else [str(bd/'spectrum'),f"inputs/kumar{n}.txt","2","1","3","1",str(k-1),"1",str(W),"200","0"]
    t=time.monotonic()
    p=subprocess.run(c,input=v if m=='gap'else '',capture_output=True,timeout=500,text=True)
    sec=time.monotonic()-t
    assert p.returncode==0 and 'timeout'not in p.stdout,(p.stderr,p.stdout[-256:])
    (o/f"spec{n}-{m}.log").write_text(p.stdout)
    print(n,m,round(sec,5),p.stdout.splitlines()[-1],flush=True)
