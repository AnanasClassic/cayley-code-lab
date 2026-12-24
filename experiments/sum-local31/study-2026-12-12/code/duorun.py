from duoplan import methods,label
from pathlib import Path
import panorun as p
import os,json,sys,subprocess
def check():
    cases={v['family']:v['id']for v in p.inputs('duodev')}
    rank=int(os.getenv("SLURM_PROCID","0")); nt=int(os.getenv("SLURM_NTASKS","1"))
    count=0
    for h in list(cases.values())[rank::nt]:
        def local(m,b='duo'):
            nonlocal count
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt',m,'97251','120',str(p.l.clock()),'31']
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            return [x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','grade'],['F','addr'])]
        from duoplan import configure,blend
        for t,m in methods().items():
            ref=local(m,'blend');a=local(label(m))
            assert ref==a,(m,ref[-4:],a[-4:])
        for g,k in ((4,3),(5,4),(6,3),(6,5)):
            m=configure(blend(1,g,k,18),keep=0)
            a=local(label(m))
            for d in (1,2,3,4):
                q=label(m,d);z=local(q)
                if Path(os.environ['BINDIR'],'j_scalar').exists():assert z==local(q,'j_scalar')
                assert a[-2][0:2]==['F','m'] and a[-2][2]==z[-2][2]
                if d==1:
                    assert z[-2][3]==a[-2][3] and z[:-4]==a[:-4] and z[-3]==a[-3]
                    assert int(z[-4][3])==2*int(a[-4][3]) and int(z[-2][4])==2*int(a[-2][4])
    print('schedule replay',rank,count,'OK',flush=True)
origin=p.run
def go(h,m,s,t):
    p.select=lambda u:'j_scalar' if m.startswith('z-')else 'blend'if m.startswith('b-')else 'duo'
    return origin(h,'j'+m[1:]if m.startswith('z-')else m,s,t)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.run=go;p.runall(sys.argv[1])
