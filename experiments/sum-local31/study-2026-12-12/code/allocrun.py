"""Invoke all policies in a single executable with common timers and work counters."""
import panorun as p
from pathlib import Path
import json,subprocess,os,sys
def unpack(m):
    name,period=m.split('@')
    exe='alloc_scalar'if name.startswith('z-')else 'alloc'
    return 'w'+name[1:],period,exe
standard=p.run
def go(h,m,s,t):
    b,j,e=unpack(m);p.select=lambda _:e
    os.environ["MIX_EVERY"]=j
    return standard(h,b,s,t)
def qa(label):
    D=p.inputs(label)
    M=sorted(json.load(open("results/"+label+"/plan.json"))['groups'][0][2])
    rank=int(os.environ.get("SLURM_PROCID","0"));tasks=int(os.environ.get("SLURM_NTASKS","1"))
    upto=int(os.environ.get("QA_ROUNDS","67"))
    paths=events=0
    cases={v["family"]:v["id"]for v in D}
    for h in list(cases.values())[rank::tasks]:
        def replay(m,exe):
            nonlocal paths,events
            b,j,e=unpack(m)
            z=subprocess.run([str(Path(os.environ["BINDIR"],exe)),'inputs/'+h+'.txt',b,'17675135','120','0',str(upto)],
               text=True,capture_output=True,env={**os.environ,"VALIDATE":"1","MIX_EVERY":"13"})
            if z.returncode:raise ValueError((h,m,exe,z.stderr[-500:],z.stdout[-400:]))
            ev=p.l.parse(z.stdout);p.l.verify(h,ev)
            lines=[t.split()for t in z.stdout.splitlines()]
            news=[t[2:]for t in lines if t[0]in('W','U')]
            stats=next(t[1:-1]for t in lines if t[0]=='S')
            assert int(stats[0])==upto
            diag=[t for t in lines if t[0]=='F'and t[1]!='goals']
            paths+=1;events+=len(ev)
            return news,stats,diag
        for m in sorted(set(t.split('@')[0]+'@13' for t in M if t[0]=='w')):
            z=replay(m,"alloc")
            if Path(os.environ["BINDIR"],"alloc_scalar").exists():assert replay(m,"alloc_scalar")==z
    print('QA',rank,paths,events,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:qa(sys.argv[1])
    else:
        p.run=go;p.runall(sys.argv[1])
