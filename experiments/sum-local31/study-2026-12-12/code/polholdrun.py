"""Frozen P,L,S,T,N. Pair and impulse runs have one clock origin per process."""
import os,sys,subprocess,json
from pathlib import Path
import panorun as p
from policytrain import encode,init,DIMS
models={}
baseline=p.run
def run(name,m,seed,sec,rounds=4096,validate=False):
    if m.startswith('i-'):return baseline(name,m,seed,sec)
    binary=Path(os.environ['BINDIR'],'policy')
    path=Path('inputs',name+'.txt')
    pair,mode=m.split('-')
    text=None;w='-'
    if mode in DIMS:
        model=models[mode];w=model['id'];text=encode(w,model['params'])
        candidate=pair+'-policy'
    else:candidate=m
    env={**os.environ}
    if validate:env['VALIDATE']='1'
    cmd=[str(binary),str(path),candidate,str(seed),str(sec)]
    start=p.l.clock()
    q=subprocess.run(cmd+[str(start),str(rounds)],input=text,capture_output=True,timeout=sec+95,text=True,env=env)
    wall=p.l.clock()-start
    if q.returncode:raise ValueError((cmd,q.returncode,q.stderr[-500:],q.stdout[-500:]))
    events=p.l.parse(q.stdout)
    counts=dict(chosen=m,policy=w,file=signature)
    for ln in q.stdout.splitlines():
        x=ln.split()
        if not x:continue
        if x[0]=='S':counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
        if x[0]=='B':counts['moves']=list(map(int,x[1:]))
        if x[0]in('T','F','M','U','L'):counts.setdefault('record',[]).append(x)
    assert counts['bases']>=rounds>0,(name,m,counts)
    return events,counts,wall
def qa():
    rows=p.inputs('levelwork')
    sample=list({v['family']:v['id']for v in rows}.values())
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    total=0
    for h in sample[rank::tasks]:
        keys=set();costs=set();moves={}
        for g in [*DIMS,'rich','log','corr','zero']:
            for j in ('hit','all','common'):
                m=j+'-'+g
                events,c,w=run(h,m,27214335,0,20,True)
                p.l.verify(h,events);total+=1
                fixed=next(x for x in c['record']if x[:2]==['F','fixed'])
                f=next(x for x in c['record']if x[:2]==['F','same'])
                assert moves.setdefault(g,c['moves'])==c['moves']
                if j!='hit':
                    costs.add(tuple(fixed[6:10]));keys.add((j,f[-1]))
        assert len(keys)==2 and len(costs)==1
    print('parameterized trajectories',rank,total,'OK')
if __name__=='__main__':
    if sys.argv[1]=='initial':
        models={k:dict(id=k+'0.00',params=init(k+'0'))for k in DIMS}
        signature='initial'
        qa()
    else:
        f=Path('tables/poltrain-winners.json');signature=p.l.digest(f)
        models=json.loads(f.read_text());assert set(models)==set(DIMS)
        if sys.argv[1]=='qa':qa()
        else:
            assert sys.argv[1]=='polhold'
            assert json.load(open('results/polhold/plan.json'))['rounds']==4096
            p.run=run
            p.runall('polhold')
