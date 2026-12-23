from pjoinplan import arm,policy,original as arms
import panorun as p
from pathlib import Path
import os,json,sys,subprocess
def check():
    H=p.inputs(sys.argv[1])
    rank=int(os.environ.get("SLURM_PROCID","0")); nt=int(os.environ.get("SLURM_NTASKS","1"))
    cases=[x['id']for j,x in enumerate(H)if j%6==0]
    count=0;a=arms()
    for h in cases[rank::nt]:
        def local(m,b='protect',n=10):
            nonlocal count
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt',m,'97251','120',str(p.l.clock()),str(n)]
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            return [x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','grade'],['F','addr'],['F','clip'],['F','pairs'])]
        for t in ('main','plain','short'):
            m=a[t];ref=local(m,'locks')
            assert ref==local(m)
        for t in (policy(1,3,b=3,t=5),policy(2,3,b=3,t=5),policy(3,3,b=1,t=3),policy(1,3,b=1,t=4,u=66)):
            z=local(t);assert z==local(t,'e_scalar')
        for style in (0,1,3,4,5,9,13):
            m=arm(style,48 if style<4 else 88,14,b=2,t=5)
            assert local(m)==local(m,'e_scalar')
    print('protected replay' ,rank,count,'OK',flush=True)
origin=p.run
def go(h,m,s,t):
    p.select=lambda u:'e_scalar'if m.startswith('z-')else 'protect'
    return origin(h,m.removeprefix('z-'),s,t)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.run=go;p.runall(sys.argv[1])
