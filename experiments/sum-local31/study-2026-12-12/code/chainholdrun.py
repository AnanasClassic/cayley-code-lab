from chainholdplan import ARMS,SECONDS,MAXIMUM,NODES,presentation,digest,RUNS
import tiermeet as t,chainsolve as c
import manypass,flatdistance as f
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
    assert len({(x['row_bound'],x['hashgroups'],x['groups'],x['residual'])for x in cases})==1
def group(row,key,power,order,folder,seconds=SECONDS):
    pres=presentation(row,key);n,H,pi=pres
    out=[]
    for label in order:
        mode,col=ARMS[label]
        t0=time.monotonic()
        G,k,_=f.generator(n,H)
        sets,progress=manypass.discover(G,P=8,rounds=8,seed=key)
        pre=time.monotonic()-t0
        params=dict(rank=8,maximum=MAXIMUM,provided=sets,seed=key,power=power,seconds=max(.00001,seconds-pre))
        if col:
            v=t.solve(n,H,policy=mode,colors=col,nodes=NODES,exe=folder/'capmeet',**params)
        else:
            v=c.solve(n,H,method=mode,exe=folder/'chainmeet',**params)
        v['total']=time.monotonic()-t0;v['method']=label;v['pre']=pre
        v['progress']=progress;v['hashgroups']=digest(json.dumps(sets).encode())
        out.append(v)
    check(row,pres,out)
    return out
def one(label):
    slot=tuple(sorted(os.sched_getaffinity(0)));assert len(slot)==1
    rank=int(os.environ['SLURM_PROCID']);N=int(os.environ['SLURM_NTASKS'])
    folder=Path(os.environ['BINDIR'])
    header=dict(cpu=slot,rank=rank,slurm=os.environ['SLURM_JOB_ID'],
      wave=Path(os.environ['CW_PLACE']).name,host=socket.gethostname(),
      binaries={b:digest((folder/b).read_bytes())for b in ('capmeet','chainmeet')})
    dest=Path('results',label)
    plan=json.load(open(dest/'plan.json'))['groups']
    entries={v['id']:v for v in json.load(open(label+'.json'))}
    for i in range(rank,len(plan),N):
        name,key,power,order=plan[i];out=dest/f'{i:05d}.json.gz'
        if out.exists():
            x=json.loads(gzip.decompress(out.read_bytes()))
            assert (x['name'],x['seed'],x['power'],[y['method']for y in x['rows']])==(name,key,power,order)
            assert x['binaries']==header['binaries']
            continue
        ans=group(entries[name],key,power,order,folder)
        data=dict(**header,name=name,seed=key,power=power,rows=ans)
        tmp=out.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
        tmp.replace(out)
        print(i,rank,name,key,len(ans),sum(v['queries']for v in ans),round(sum(v['total']for v in ans),6),flush=True)
if __name__=='__main__':one(sys.argv[1])
