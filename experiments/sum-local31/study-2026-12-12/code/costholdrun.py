from costplan import methods,label
from pathlib import Path
import panorun as p
import os,json,sys,subprocess
def check():
    cases={v['family']:v['id']for v in p.inputs('costhold')}
    rank=int(os.getenv("SLURM_PROCID","0")); nt=int(os.getenv("SLURM_NTASKS","1"))
    count=0
    for h in list(cases.values())[rank::nt]:
        def local(m,b='costrecords',steps=11):
            nonlocal count
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt',m,'97251','120',str(p.l.clock()),str(steps)]
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            return [x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','grade'],['F','addr'],['F','left'],['F','right'])]
        for t,m in methods().items():
            for g in (0,1):
                n=2050 if g and t=='D'else 13
                seq=[]
                for d in (0,1,4):
                    q=label(m,d,50,g);a=local(q,steps=n)
                    if Path(os.environ['BINDIR'],'c_scalar').exists():assert a==local(q,'c_scalar',n)
                    seq.append(a)
                for side in (-4,-5):
                    a,b,c=(v[side]for v in seq)
                    assert a[1]in('left','right') and a[:5]==b[:5]==c[:5] and int(b[-1])<=min(int(a[-1]),int(c[-1]))
                assert len({q[-2][2]for q in seq})==1
    print('cost replay',rank,count,'OK',flush=True)
origin=p.run
def go(h,m,s,t):
    p.select=lambda u:'c_scalar' if m.startswith('z-')else 'locks'if m.startswith('t-')else 'bundle'if m.startswith('w-')else 'costrecords'
    return origin(h,'c'+m[1:]if m.startswith('z-')else m,s,t)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.run=go;p.runall(sys.argv[1])
