from localplan import methods,label
from pathlib import Path
import panorun as p
import os,json,sys,subprocess
def check():
    cases={v['family']:v['id']for v in p.inputs('localdev')}
    rank=int(os.getenv("SLURM_PROCID","0")); nt=int(os.getenv("SLURM_NTASKS","1"))
    count=0
    for h in list(cases.values())[rank::nt]:
        def local(m,b='locks',steps=11):
            nonlocal count
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt',m,'97251','120',str(p.l.clock()),str(steps)]
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            return [x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','grade'],['F','addr'])]
        for t,m in methods().items():
            ref=local(m,'blend');a=local(label(m,0))
            assert ref==a,(m,ref[-4:],a[-4:])
        for e,(d,r)in enumerate([(1,0),(1,50),(1,100),(2,100),(3,100)]):
            m=label(methods()['V'],d,r)
            n=2050 if e==0 else 31
            z=local(m,steps=n)
            if Path(os.environ['BINDIR'],'t_scalar').exists():assert z==local(m,'t_scalar',n)
    print('local replay',rank,count,'OK',flush=True)
origin=p.run
def go(h,m,s,t):
    p.select=lambda u:'t_scalar' if m.startswith('z-')else 'blend'if m.startswith('b-')else 'bundle'if m.startswith('w-')else 'locks'
    return origin(h,'t'+m[1:]if m.startswith('z-')else m,s,t)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.run=go;p.runall(sys.argv[1])
