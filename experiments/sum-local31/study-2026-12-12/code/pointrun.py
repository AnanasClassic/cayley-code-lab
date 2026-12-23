from pointdevplan import previous
import panorun as p
from pathlib import Path
import json,subprocess,os,sys
def unpack(m):
    if m.startswith('c-'):return m,'2048','pointlegacy'
    name,period=m.split('@')
    exe='pointscalar'if name.startswith('z-')else 'projective'
    return 'w'+name[1:],period,exe
standard=p.run
def go(h,m,s,t):
    b,j,e=unpack(m);p.select=lambda _:e
    os.environ["MIX_EVERY"]=j
    if b.startswith('c-'):os.environ.pop("FLOOR_WORK",None)
    elif os.getenv("POINT_FLOOR"):os.environ["FLOOR_WORK"]="1"
    return standard(h,b,s,t)
def qa(label):
    D=p.inputs(label)
    M=sorted(json.load(open("results/"+label+"/plan.json"))['groups'][0][2])
    rank=int(os.environ.get("SLURM_PROCID","0"));tasks=int(os.environ.get("SLURM_NTASKS","1"))
    upto=int(os.environ.get("QA_ROUNDS","51"))
    paths=events=0
    cases={v["family"]:v for v in D}
    for v in list(cases.values())[rank::tasks]:
        h=v['id']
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
            if m.startswith('w-') and int(m.split('-')[1])>=20:
                kinds=[list(map(int,t[2:5]))for t in diag if t[1]=='inner']
                assert sorted(v['params']['kinds'])==kinds,(h,m,kinds,v['params'])
            paths+=1;events+=len(ev)
            return news,stats,diag
        for m in sorted(set(t.split('@')[0]+'@13' for t in M if t[0]=='w')):
            z=replay(m,"projective")
            if Path(os.environ["BINDIR"],"pointscalar").exists():assert replay(m,"pointscalar")==z
        for m in previous().values():replay(m,'pointlegacy')
    print('QA',rank,paths,events,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:qa(sys.argv[1])
    else:
        p.run=go;p.runall(sys.argv[1])
