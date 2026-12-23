"""Wall-clock portfolios. Inputs are never labelled for any heuristic solver."""
from pathlib import Path
import subprocess,random,time,math,hashlib
clock=lambda:time.clock_gettime(time.CLOCK_MONOTONIC)
BASE='sd-0-14-4-50-0'
I4='i-4-10-0-0';I10='i-10-10-1-32'
XL='xa-50-45-0-128-1-12-2048-0'
D2='ma-75-100-150-128-1-12-2048-3'
ARMS=[I4,I10,XL,D2,BASE]
def exe(m):
    return {'s':'wide','i':'impulse','m':'mixbig','x':'temper'}[m[0]]
def search(build,path,policy,seed,budget,start):
    events=[];work={};stages=[]
    def visit(m,i,end):
        when=clock()-start
        if end-when<.002:return (math.inf,math.inf)
        app=build/exe(m)
        cmd=[str(app),str(path),m,str(i),str(end),str(start)]
        p=subprocess.run(cmd,capture_output=True,timeout=end-when+10.,text=True)
        if p.returncode:raise RuntimeError((cmd,p.returncode,p.stderr[-300:]))
        local=(math.inf,math.inf)
        for ln in p.stdout.splitlines():
            x=ln.split()
            if x[0]=='S':
                for k,v in zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])):
                    work[k]=work.get(k,0)+v
            if x[0]!='W':continue
            u=float(x[1]);w=int(x[2]);ids=list(map(int,x[3:]))
            if u>end:continue
            local=min(local,(w,u-when))
            if not events or events[-1][1]>w:events.append([u,w,ids])
        stages.append([m,i,when,end,local[0]if math.isfinite(local[0])else None,clock()-start])
        return local
    if policy=='degree':
        h=path.read_bytes().splitlines();deg=sum(r.count(b'1')for r in h)/len(h[0])
        visit(I4 if deg<=3.25 else XL,seed,budget)
    elif policy in ('fifths','race'):
        rnd=random.Random(seed^1594283)
        arms=ARMS[:];rnd.shuffle(arms)
        # Shared seed on the first visit. Every later visit starts afresh.
        if policy=='fifths':
            for j,m in enumerate(arms):visit(m,seed,budget*(j+1)/len(arms))
        else:
            width=min(.075,.03*budget)
            score={m:visit(m,seed,width*(j+1))for j,m in enumerate(arms)}
            a=sorted(arms,key=lambda x:score[x])[:2]
            for j,m in enumerate(a):
                q=visit(m,rnd.getrandbits(63),width*len(arms)+budget*.08*(j+1))
                score[m]=min(score[m],q)
            pick=min(a,key=lambda x:score[x])
            visit(pick,rnd.getrandbits(63),budget)
    else:visit(policy,seed,budget)
    work['stages']=stages
    return events,work,clock()-start

