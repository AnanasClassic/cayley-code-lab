from qpanel import *
import math

def solve(root,path,m,seed,sec):
    t0=now()
    cmd=[str(root/'permevo'),str(path),m,str(seed),str(sec),str(t0),'1000000000000']
    proc=subprocess.run(cmd,capture_output=True,timeout=sec+20,text=True,check=True)
    wall=now()-t0
    return parse(proc.stdout,wall)

def parse(out,wall):
    events=[];A=[];C=[];end=None
    for s in out.splitlines():
        p=s.split()
        if p[0]=='W':events.append([float(p[1]),int(p[2]),list(map(int,p[3:]))])
        elif p[0]=='A':
            A.append(list(map(int,p[1:])))
            assert len(events)==len(A) and len(A[-1])==4
        elif p[0]=='C':
            C.append([*map(int,p[1:4]),float(p[4])])
            assert C[-1][0]==len(C)*10000 and C[-1][2]==events[-1][1] and C[-1][3]<=wall+.00002
        elif p[0]=='END':
            assert not end
            end=[*map(int,p[1:6]),float(p[6])]
        else:raise ValueError(s[:80])
    assert len(events)==len(A)==end[4] and end[5]<=wall+.00002 and len(C)==end[0]//10000
    assert (not A and end[0]==0) or (A and A[0][0]==1)
    counts=dict(trials=end[0],trace=end[1],update=end[2],fresh=end[3],observed=end[4],stop=end[5],epochs=C,history=A)
    return events,counts,wall

def checkpair(x,y):
    # Compare every complete epoch and every improvement within the common prefix.
    ax,ay=[r['counts']for r in (x,y)]
    n=min(ax['trials'],ay['trials'])
    L=n//10000
    assert [r[:3]for r in ax['epochs'][:L]]==[r[:3]for r in ay['epochs'][:L]]
    def path(v):
        return [(c[0],c[3],w,b)for c,(t,w,b)in zip(v['counts']['history'],v['events'])if c[0]<=n]
    assert path(x)==path(y)
    if x['counts']['trials']==y['counts']['trials']:assert ax['trace']==ay['trace']
    return n,L

def measure(root,h,path,plan,seed,m,sec):
    data=path.read_bytes()
    ts=time.time()
    if m=='local':events,c,wall=native(root,path,plan['methods'][m],m,seed,sec)
    else:events,c,wall=solve(root,path,m,seed,sec)
    verify(h,data,events,wall)
    assert .95*sec<=wall<=sec+20 or (m=='local'and events and events[-1][1]<=2),(path,m,wall)
    return dict(method=m,started=ts,wall=wall,events=events,counts=c,on_time=sum(e[0]<=sec for e in events))

def main():
    d,p,meta=getplan('evo48')
    rank=int(os.environ['SLURM_PROCID']);nt=int(os.environ['SLURM_NTASKS'])
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    root=P(os.environ['BINDIR'])
    binary={m:digest((root/m).read_bytes())for m in ('geosearch','permevo')}
    base=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.environ['SLURM_JOB_ID'],
       allocation=root.name,tasks=nt,binaries=binary,plan_sha=digest((d/'plan.json').read_bytes()))
    for j in range(rank,len(p['groups']),nt):
        i,seed,order=p['groups'][j];path=P(p['input'],i+'.txt');h=meta[i];target=d/f'{j:05d}.json.gz'
        if target.exists():
            u=json.load(gzip.open(target))
            assert (u['name'],u['seed'],[x['method']for x in u['rows']])==(i,seed,order)
            assert u['plan_sha']==base['plan_sha']
            continue
        rows=[measure(root,h,path,p,seed,m,p['seconds'])for m in order]
        arm={r['method']:r for r in rows}
        n,L=checkpair(arm['fresh'],arm['inc'])
        out=dict(**base,name=i,seed=seed,rows=rows)
        tmp=target.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),compresslevel=5));tmp.replace(target)
        print('complete',j,i,rank,len(rows),n,L,flush=True)
if __name__=='__main__':main()
