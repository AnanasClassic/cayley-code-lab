import panorun as pa
from bundleplan import *
from pathlib import Path
import os,json,sys,subprocess
from launch import clock as monotonic
def replay(label0='bundledev'):
    import check
    cases={v['family']:v['id']for v in pa.inputs('bundledev')}
    nt=int(os.getenv("SLURM_NTASKS","1"));rank=int(os.getenv("SLURM_PROCID","0"))
    tests=updates=0
    name=list(cases.values())[0]
    def go(m,exe='bundle',loops=73):
        nonlocal tests,updates
        prog=Path(os.environ['BINDIR'],exe)
        p=subprocess.run([str(prog),'inputs/'+name+'.txt',m,'9164891','120',str(monotonic()),str(loops)],
             capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'},check=True)
        events=check.parse(p.stdout);check.verify(name,events)
        lines=[t.split()for t in p.stdout.splitlines()]
        news=[t[2:]for t in lines if t[0]in('W','U')]
        stats=next(t[1:-1]for t in lines if t[0]=='S')
        assert int(stats[0])==loops
        info=next(t[2:]for t in lines if t[:2]==['F','m'])
        tests+=1;updates+=len(events)
        return info,stats,news
    for m in list(methods().values())[rank::nt]:
        base=go(label(m));old=go(m,'blend')
        assert base[1:]==old[1:]and base[0][1:]==old[0][1:]
    for m in list(design().values())[rank::nt]:
        z=go(m)
        if Path(os.environ['BINDIR'],'w_scalar').exists():assert go(m,'w_scalar')==z
    print('validated',rank,tests,updates,'improvements',flush=True)
standard=pa.run
def run(h,m,s,t):
    pa.select=lambda u:'w_scalar'if m.startswith('z-')else 'bundle'
    return standard(h,('w' if m[0]=='z'else m[0])+m[1:],s,t)
if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[2]=='replay':replay()
    else:
        pa.run=run
        pa.runall(sys.argv[1])
