from packholdplan import ARMS,D,POW,CAP,presentation,digest,RUNS
import packmeet as q,twoweight as tw
from pathlib import Path
import os,json,time,socket,sys,gzip
def check(row,pres,cases):
    n,H,pi=pres
    for v in cases:
        assert v['n']==n and v['k']==row['k']
        y={j-1 for j in v['support']}
        assert 0< v['lower']<=v['weight']==len(y) and min(y)>=0 and max(y)<n
        assert all(not sum(i in y for i in r)%2 for r in H)
    assert max(x['lower']for x in cases)<=min(x['weight']for x in cases)
def group(row,key,order,exe):
    pres=presentation(row,key);n,H,pi=pres
    answers=[]
    for label in order:
        mode,rule,col=ARMS[label]
        tw.structure.cache_clear()
        t=time.monotonic()
        v=q.solve(n,H,rank=8,limit=CAP,maximum=D,strategy=mode,seed=key,policy=rule,
                  colors=col,exe=exe,power=POW,nodes=500)
        v['total']=time.monotonic()-t;v['method']=label
        answers.append(v)
    check(row,pres,answers)
    return answers
def one(label):
    slot=tuple(sorted(os.sched_getaffinity(0)));assert len(slot)==1
    rank=int(os.environ['SLURM_PROCID']);N=int(os.environ['SLURM_NTASKS'])
    exe=Path(os.environ['BINDIR'])/'packmeet'
    header=dict(cpu=slot,rank=rank,slurm=os.environ['SLURM_JOB_ID'],
      wave=Path(os.environ['CW_PLACE']).name,host=socket.gethostname(),binaries={'packmeet':digest(exe.read_bytes())})
    dest=Path('results',label)
    plan=json.load(open(dest/'plan.json'))['groups']
    entries={v['id']:v for v in json.load(open(label+'.json'))}
    for i in range(rank,len(plan),N):
        name,key,order=plan[i];out=dest/f'{i:05d}.json.gz'
        if out.exists():
            x=json.loads(gzip.decompress(out.read_bytes()))
            assert (x['name'],x['seed'],[y['method']for y in x['rows']])==(name,key,order)
            assert x['binaries']==header['binaries']
            continue
        ans=group(entries[name],key,order,exe)
        data=dict(**header,name=name,seed=key,rows=ans)
        tmp=out.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
        tmp.replace(out)
        print(i,rank,name,key,len(ans),sum(v['listed']for v in ans),round(sum(v['total']for v in ans),6),flush=True)
if __name__=='__main__':one(sys.argv[1])
