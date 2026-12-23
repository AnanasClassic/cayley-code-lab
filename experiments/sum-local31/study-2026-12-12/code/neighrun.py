"""Replay scalar and AVX kernels for the same random basis sequence."""
import panorun as pa
from neighplan import *
from pathlib import Path
import os,json,sys,subprocess
from launch import clock as monotonic
def replay(label):
    import check
    cases={v['family']:v['id']for v in pa.inputs(label)}
    nt=int(os.getenv("SLURM_NTASKS","1"));rank=int(os.getenv("SLURM_PROCID","0"))
    tests=updates=0
    for name in list(cases.values())[rank::nt]:
        def go(m,exe='neigh'):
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
        ref=None
        for g,c in [(4,2),(5,3),(5,2),(6,3),(6,2),(6,4)]:
            for q in (0,1):
                old=go(mat(g,64,18,q,q,1))
                single=go(method(0,g,g,18,q))
                assert single==old
                base=go(method(0,g,c,18,q));near=go(method(1,g,c,18,q))
                if not q:assert base==old
                if ref is None:ref=old[0][0]
                assert base[0][0]==near[0][0]==ref==old[0][0]
                assert base[0][2:]==near[0][2:] and base[1][3:6]==near[1][3:6]
                if Path(os.environ['BINDIR'],'n_scalar').exists():
                    assert go(method(1,g,c,18,q),'n_scalar')==near
                    assert go(method(0,g,c,18,q),'n_scalar')==base
    print('validated',rank,tests,updates,'improvements, 73 bases each',flush=True)
if __name__=='__main__':
    label=sys.argv[1]
    if len(sys.argv)>2 and sys.argv[2]=='replay':replay(label)
    else:
        pa.select=lambda m:'n_scalar'if m.startswith('z-')else 'neigh'
        pa.runall(label)
