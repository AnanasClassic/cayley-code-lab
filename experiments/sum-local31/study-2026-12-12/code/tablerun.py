from pathlib import Path
import panorun as p
import os,json,sys,subprocess
origin=p.run
def go(h,m,s,t):
    p.select=lambda u:dict(z='y_scalar',y='mirror',a='aid',j='duo',v='braid',b='blend')[m[0]]
    return origin(h,'y'+m[1:]if m.startswith('z-')else m,s,t)
def check(presets=None):
    cases={v['family']:v['id']for v in p.inputs('blenddev')}
    M=sorted(presets or json.load(open("results/tablehold/plan.json"))['groups'][0][2])
    rank=int(os.getenv("SLURM_PROCID","0")); nt=int(os.getenv("SLURM_NTASKS","1"))
    count=0;audit={}
    for h in list(cases.values())[rank::nt]:
        for m in M:
            b=dict(z='y_scalar',y='mirror',a='aid',j='duo',v='braid',b='blend')[m[0]]
            cmd=[str(Path(os.environ['BINDIR'],b)),'inputs/'+h+'.txt','y'+m[1:]if m[0]=='z'else m,'97251','120',str(p.l.clock()),'41']
            r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
            assert r.returncode==0,(cmd,r.stderr)
            e=p.l.parse(r.stdout);p.l.verify(h,e)
            count+=1
            L=[t.split()for t in r.stdout.splitlines()]
            audit[m]=[x[2:]if x[0]in('W','U') else x[1:-1]if x[0]=='S'else x for x in L if x[0]in('W','U','S')or x[:2]in (['F','m'],['F','grade'],['F','addr'])]
        # A basis walk is shared by methods with the same exchange count.
        for steps in {m.split('-')[-1] for m in M}:
            assert len({v[-2][2]for m,v in audit.items() if m.split('-')[-1]==steps})==1,(h,steps)
        for m in M:
            if m[0]=='z':assert audit[m]==audit['y'+m[1:]]
            if m.startswith('y-0-'):
                a=audit[m];ref=audit['b-'+'-'.join(m.split('-')[5:])]
                assert a[-3][0:2]==['F','grade'] and a[-3][-2:]==['0','0']
                assert a[:-3]+[a[-3][:-2]]+a[-2:]==ref,(m,a[-4:],ref[-4:])
            if m.startswith('j-1-'):
                a=audit[m];ref=audit['j-0'+m[3:]]
                assert a[:-4]==ref[:-4] and a[-2][2:4]==ref[-2][2:4] and a[-3]==ref[-3]
            if m.startswith('a-1-0-'):
                assert audit[m]==audit['a-0-0'+m[5:]]
    print('table replay',rank,count,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:check()
    else:p.run=go;p.runall(sys.argv[1])
