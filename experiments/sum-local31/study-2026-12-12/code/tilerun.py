from tileplan import methods,label,configure
from pathlib import Path
import panorun as p
import os,json,sys,subprocess
def check():
    cases={v['family']:v['id']for v in p.inputs(sys.argv[1])}
    rank=int(os.getenv("SLURM_PROCID","0")); nt=int(os.getenv("SLURM_NTASKS","1"))
    count=0
    for h in list(cases.values())[rank::nt]:
        def local(m,b='tiles',nb=23):
            nonlocal count
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt',m,'97251','120',str(p.l.clock()),str(nb)]
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            return [x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','blocks'],['F','grade'],['F','addr'])]
        for t,m in methods().items():
            ref=local(configure(m,keep=0),'blend')
            a=local(label(m))
            assert a[-3][0:2]==['F','grade'] and a[-3][-4:]==['0']*4
            assert a[:-4]+[a[-3][:-4]]+a[-2:]==ref,(m,a[-4:],ref[-4:])
            for d in (1,2,3,4):
                mark=None
                for u in (0,1,2,3,4):
                    if u>=3 and t!='D':continue
                    p0=1 if t in ('V','B')else 4 if t=='G'else 2
                    q=label(m,d,u,p0);nb=5 if u>=3 else 23
                    z=local(q,nb=nb)
                    if Path(os.environ['BINDIR'],'j_scalar').exists():assert z==local(q,'j_scalar',nb),(q,h)
                    assert z[-2][:2]==['F','m']
                    if u<3:assert a[-2][2]==z[-2][2]
                    cur=z[-4][8:14]+[z[-2][2],z[-2][4]]
                    if u in (0,3):mark=cur
                    else:assert mark==cur
    print('joint search replay',rank,count,'OK',flush=True)
origin=p.run
def go(h,m,s,t):
    p.select=lambda u:'j_scalar' if m.startswith('z-')else 'blend'if m.startswith('b-')else 'mirror'if m.startswith('y-')else 'tiles'
    return origin(h,'j'+m[1:]if m.startswith('z-')else m,s,t)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.run=go;p.runall(sys.argv[1])
