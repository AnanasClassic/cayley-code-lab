import os,sys,subprocess,json
from pathlib import Path
import panorun as p
from foldplan import name
baseline=p.run
def go(h,m,s,t,rounds=0,app='fold',qa=False):
    if m.startswith('i-'):return baseline(h,m,s,t)
    if m.startswith('z-'):m=m[2:];app='fold_scalar'
    binary=Path(os.environ['BINDIR'],app);path=Path('inputs',h+'.txt')
    env={**os.environ}
    if qa:env['VALIDATE']='1'
    if not rounds:env['QUOTA_WALL']='1'
    start=p.l.clock()
    z=subprocess.run([str(binary),str(path),m,str(s),str(t),str(start),str(rounds)],capture_output=True,timeout=t+95,text=True,env=env)
    wall=p.l.clock()-start
    if z.returncode:raise ValueError((h,m,z.returncode,z.stderr[-500:],z.stdout[-400:]))
    events=p.l.parse(z.stdout);cnt=dict(chosen=m)
    for ln in z.stdout.splitlines():
        x=ln.split()
        if not x:continue
        if x[0]=='S':cnt.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
        if x[0]=='B':cnt['moves']=list(map(int,x[1:]))
        if x[0]in('T','F','M','U','L'):cnt.setdefault('record',[]).append(x)
    assert cnt['bases']>=max(1,rounds),(h,m,cnt)
    return events,cnt,wall
def replay(label):
    rows=p.inputs('folddev')
    ids=list({v['family']:v['id']for v in rows}.values())
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    total=0
    for h in ids[rank::tasks]:
        def check(m,b):
            nonlocal total
            events,c,w=go(h,m,91267284,0,27,b,True)
            p.l.verify(h,events);total+=1
            r=c.pop('record')
            info=[z[2:]for z in r if z[0]=='U']
            for v,(t,g,_)in zip(info,events):assert g==int(v[0])
            return c,info,[t[1:]for t in events]
        for g in ('log','corr'):
            base=check('hit-'+g,'policy')
            assert base==check('hit-'+g,'fold')
            for size in (1,8,32,64):
                for o in (0,2,5):
                    m=name(g,size,o,3,15)
                    a=check(m,'fold')
                    assert a[0]['moves']==base[0]['moves']
                    if Path(os.environ['BINDIR'],'fold_scalar').exists():assert a==check(m,'fold_scalar')
            for obs in (1,2):
                m=name(g,8,obs,3,18,mode="top");a=check(m,'fold')
                assert a[0]['moves']==base[0]['moves']
                if Path(os.environ['BINDIR'],'fold_scalar').exists():assert a==check(m,'fold_scalar')
    print('fold replay',rank,total,'OK',flush=True)
if __name__=='__main__':
    if len(sys.argv)>2:replay(sys.argv[1])
    else:
        label=sys.argv[1];b=json.load(open('results/'+label+'/plan.json'))['rounds']
        p.run=lambda h,m,s,t:go(h,m,s,t,b)
        p.runall(label)
