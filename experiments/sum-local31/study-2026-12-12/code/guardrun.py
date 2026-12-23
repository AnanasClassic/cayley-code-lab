from guardplan import arms
from pathlib import Path
import panorun as p
import os,json,sys,subprocess
def check():
    cases={v['family']:v['id']for v in p.inputs('bundlehold')}
    rank=int(os.getenv("SLURM_PROCID","0")); nt=int(os.getenv("SLURM_NTASKS","1"))
    count=0;a=arms()
    for h in list(cases.values())[rank::nt]:
        def local(m,b='guards'):
            nonlocal count
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt',m,'97251','120',str(p.l.clock()),'41']
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            return [x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','grade'],['F','addr'])]
        for t in ('fit','plain','unique'):
            m=a[t];ref=local(m[m.index('-w-')+1:],'bundle')
            assert ref==local(m)
        for t in ('walk','random','unpunctured'):
            m=a[t].replace('-2048-','-23-')
            z=local(m);assert z==local(m,'g_scalar')
    print('guard replay',rank,count,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.select=lambda u:'guards';p.runall(sys.argv[1])
