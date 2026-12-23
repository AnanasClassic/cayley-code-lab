"""Replay previous potentials; then compare within one common binary."""
import os,sys,subprocess,json
from pathlib import Path
import panorun as p
M={'e-log':('temper','xa-50-45-0-128-1-12-2048-0'),
   'e-pair':('mixbig','ma-75-0-0-128-1-12-2048-0'),
   'e-zero':('mixbig','ma-0-0-0-128-1-12-2048-0'),
   'e-center':('mixbig','ma-75-100-0-128-1-12-2048-0'),
   'e-rich':('mixbig','ma-75-100-150-128-1-12-2048-3')}
def qa(label):
    cases={o['family']:o['id']for o in p.inputs(label)}
    ids=list(cases.values())[int(os.getenv('SLURM_PROCID',0))::int(os.getenv('SLURM_NTASKS',1))]
    total=0;words=0;points=0
    for h in ids:
        def run(b,m):
            nonlocal total,words,points
            rounds=97
            command=[str(Path(os.environ.get('BINDIR','build'),b)),'inputs/'+h+'.txt',m,'3891147','0'if b=='energetic'else'90',str(p.l.clock()),str(rounds)]
            r=subprocess.run(command,env={**os.environ,'VALIDATE':'1'},capture_output=True,text=True,check=True)
            events=p.l.parse(r.stdout);p.l.verify(h,events);total+=1;words+=len(events)
            x=[s.split()for s in r.stdout.splitlines()]
            history=[t[2:]for t in x if t[0]in('U','W')]
            counts=next(t[1:-1]for t in x if t[0]=='S')
            assert int(counts[0])==rounds
            points+=int(counts[2])
            return history,counts,next(t[1:]for t in x if t[0]=='B')
        for key,prior in M.items():
            a=run('energetic',key);b=run(*prior)
            assert a==b,(h,key,a[1:],b[1:])
        for key in ('e-rate','e-fixed','e-corr','e-anti'):run('energetic',key)
    print(len(ids),'matrix checks',total,'runs',words,'witnesses',points,'total evaluations, paths matched')
if __name__=='__main__':
    if len(sys.argv)>2:qa(sys.argv[1])
    else:
        assert json.load(open('results/'+sys.argv[1]+'/plan.json'))['rounds']==4096
        p.select=lambda m:'energetic'
        p.runall(sys.argv[1])
