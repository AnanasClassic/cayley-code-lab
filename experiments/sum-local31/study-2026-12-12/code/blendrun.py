"""Replay pairs before any timings, on earlier inputs."""
import panorun as pa
from blendplan import *
from pathlib import Path
import os,json,sys,subprocess
from launch import clock as monotonic
def replay(label='blenddev'):
    import check
    cases={v['family']:v['id']for v in pa.inputs(label)}
    nt=int(os.getenv("SLURM_NTASKS","1"));rank=int(os.getenv("SLURM_PROCID","0"))
    tests=updates=0
    for name in list(cases.values())[rank::nt]:
        def go(m,exe='blend'):
            nonlocal tests,updates
            prog=Path(os.environ['BINDIR'],exe)
            p=subprocess.run([str(prog),'inputs/'+name+'.txt',m,'9164891','120',str(monotonic()),'73'],
                 capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'},check=True)
            events=check.parse(p.stdout);check.verify(name,events)
            lines=[t.split()for t in p.stdout.splitlines()]
            news=[t[2:]for t in lines if t[0]in('W','U')]
            stats=next(t[1:-1]for t in lines if t[0]=='S')
            assert int(stats[0])==73
            info=next(t[2:]for t in lines if t[:2]==['F','m'])
            tests+=1;updates+=len(events)
            return info,stats,news
        for rule,g,c in [(0,3,3),(0,4,4),(0,6,6),(1,4,2),(1,5,3),(1,6,3),(1,6,2)]:
            p=blend(rule,g,c,18,0);base=go(p)
            a='a'+p[3:]
            original=go(a,'neigh')
            assert base==original,(p,base,original)
            for pad in (1,2,3):
                w=blend(rule,g,c,18,pad)
                z=go(w)
                assert z[0][0]==base[0][0] and z[1][3:6]==base[1][3:6]
                if Path(os.environ['BINDIR'],'b_scalar').exists():assert go(w,'b_scalar')==z
    print('validated',rank,tests,updates,'improvements, 73 bases each',flush=True)
standard=pa.run
def run(h,m,s,t):
    pa.select=lambda u:'b_scalar'if m.startswith('z-')else 'neigh' if m.startswith('a-')else 'blend'
    return standard(h,('b' if m[0]=='z'else m[0])+m[1:],s,t)
if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[2]=='replay':replay()
    else:
        pa.run=run
        pa.runall(sys.argv[1])
