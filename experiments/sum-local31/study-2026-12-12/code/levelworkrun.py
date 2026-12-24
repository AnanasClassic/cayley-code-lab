import os,sys,subprocess,json
from pathlib import Path
import panorun as p
def qa(label):
    ms=['log','rich','zero','corr']
    ids=[o['id']for o in {x['family']:x for x in p.inputs(label)}.values()]
    ids=ids[int(os.getenv('SLURM_PROCID',0))::int(os.getenv('SLURM_NTASKS',1))]
    total=0
    for h in ids:
        def run(b,m):
            nonlocal total
            rounds=14
            command=[str(Path(os.environ.get('BINDIR','build'),b)),'inputs/'+h+'.txt',m,'3827249','0',str(p.l.clock()),str(rounds)]
            r=subprocess.run(command,env={**os.environ,'VALIDATE':'1'},capture_output=True,text=True,check=True)
            events=p.l.parse(r.stdout);p.l.verify(h,events);total+=1
            x=[s.split()for s in r.stdout.splitlines()]
            history=[t[2:]for t in x if t[0]in('U','W')]
            counts=next(t[1:-1]for t in x if t[0]=='S')
            assert int(counts[0])==rounds
            return history,counts,next(t[1:]for t in x if t[0]=='B'),next((t[2:]for t in x if t[:2]==['F','same']),None)
        keys=set();costs=set()
        for m in ms:
            a=run('energetic','e-'+m)
            b=run('levelwork','hit-'+m)
            c=run('levelwork','all-'+m)
            d=run('levelwork','common-'+m)
            assert a[:3]==b[:3] and b[2]==c[2]==d[2]
            assert c[3][1:3]==d[3][1:3]
            keys.add(d[3][-1]);costs.add(tuple(c[1][2:6]));costs.add(tuple(d[1][2:6]))
        assert len(keys)==len(costs)==1
    print(len(ids),'matrices,',total,'tests. Exact common partner sequence and proposal counters OK.')
if __name__=='__main__':
    if len(sys.argv)>2:qa(sys.argv[1])
    else:
        assert json.load(open('results/'+sys.argv[1]+'/plan.json'))['rounds']==4096
        p.select=lambda m:'levelwork'
        p.runall(sys.argv[1])
